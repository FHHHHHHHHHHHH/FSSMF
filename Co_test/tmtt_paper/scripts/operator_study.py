"""Build the Fig. 5 data and audit two representations of the frozen R4 operator."""

import csv
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


PAPER = Path(__file__).resolve().parents[1]
JOINT = PAPER.parent
RESULTS = JOINT / "results"
ARCHIVE = JOINT.parent / "1015" / "conditioning"
sys.path.insert(0, str(JOINT))

from rf_model import OPA
from sources.ssmf_core import state
from ssmf_operator import SSMFModel, _delay, _design, _layout, _quantize, commands


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def condition(matrix):
    rms = np.sqrt(np.mean(abs(matrix)**2, axis=0))
    return float(np.linalg.cond(matrix)), float(np.linalg.cond(matrix / rms))


def substitute(coefficients, alpha, beta):
    """Coefficients of p(alpha + beta * xi) in ascending powers of xi."""
    order = coefficients.shape[-1] - 1
    return np.stack([
        sum(comb(k, j) * alpha**(k - j) * beta**j * coefficients[..., k]
            for k in range(j, order + 1))
        for j in range(order + 1)
    ], axis=-1)


def max_component(values):
    return float(np.max(np.abs(np.stack((values.real, values.imag)))))


def integer_replay(model, x, gains, bipolar, bits, frac):
    """Reference replay with q or exactly mapped signed xi for the main path."""
    words, input_clips = _quantize(np.column_stack(commands(x)), 16, 15)
    a, main_clips = _quantize(gains, bits, frac)
    b, cross_clips = _quantize(model.cross, bits, frac)
    stats = dict(input_saturation=input_clips, coefficient_clips=main_clips + cross_clips,
                 q_upper_clamp=0, horner_saturation=0, cross_feature_saturation=0,
                 accumulator_overflow=0, output_saturation=0)
    c, d = (words[:, 0] + words[:, 1]) >> 1, (words[:, 0] - words[:, 1]) >> 1
    q_raw = np.sum(c*c, axis=1) >> 12
    stats["q_upper_clamp"] = int(np.count_nonzero(q_raw > 65536))
    q = np.minimum(q_raw, 65536)
    main_q = 2*q - 65536 if bipolar else q
    q2 = q*q >> 16
    powers = (np.full(len(x), 65536, dtype=np.int64), q, q2, q2*q >> 16)
    _, _, _, slots = _layout("R4")
    modes = [c, d]
    z = []

    def clip(values, width, counter):
        limit = 1 << (width - 1)
        stats[counter] += int(np.count_nonzero((values < -limit) | (values >= limit)))
        return np.clip(values, -limit, limit - 1)

    def multiply(signal, gain):
        i, j = signal.T
        real, imag = gain.T
        return np.column_stack((i*real-j*imag, i*imag+j*real)) >> frac

    for t, own in enumerate(modes):
        total = np.zeros_like(own)
        for tap in range(a.shape[1]):
            state_words = _delay(main_q, tap)[:, None]
            gain = a[t, tap, -1]
            for k in reversed(range(a.shape[-2] - 1)):
                gain = clip((gain*state_words >> 16) + a[t, tap, k], bits,
                            "horner_saturation")
            total += multiply(_delay(own, tap), gain)
            stats["accumulator_overflow"] += int(np.count_nonzero(
                (total < -2**31) | (total >= 2**31)))
        for slot, (tap, order) in enumerate(slots):
            feature = _delay(modes[1-t]*powers[order][:, None] >> 16, tap)
            feature = clip(feature, 16, "cross_feature_saturation")
            total += multiply(feature, b[t, slot])
            stats["accumulator_overflow"] += int(np.count_nonzero(
                (total < -2**31) | (total >= 2**31)))
        z.append(total)
    result = clip(np.stack((z[0]+z[1], z[0]-z[1]), axis=1), 16,
                  "output_saturation")
    if stats["accumulator_overflow"]:
        raise ArithmeticError("Frozen coordinate audit exceeded the 32-bit modal accumulator")
    return (result[..., 0] + 1j*result[..., 1]) / 32768, stats


def affine_study():
    model = SSMFModel.load(RESULTS / "R4.npz")
    with np.load(RESULTS / "training_data.npz", allow_pickle=False) as training:
        x = training["x"]
    c, d, q = state(*commands(x))
    xi = 2*q - 1
    domain = (float(q.min()), float(q.max()))
    scales = {"q": (0., 1.), "xi_full": (.5, .5),
              "xi_training": (sum(domain)/2, (domain[1] - domain[0])/2)}
    domains, numeric, quantized = [], [], []
    main_count = model.main.size
    _, _, mt, slots = _layout("R4")
    modal_vectors = [(c, d), (d, c)]
    coefficients = {name: substitute(model.main, *affine) for name, affine in scales.items()}
    test_seeds = read_json(RESULTS / "run_manifest.json")["test_seeds"]
    records = [(None, x, None)]
    for seed in test_seeds:
        with np.load(RESULTS / f"waveforms_{seed}.npz", allow_pickle=False) as test:
            records.append((seed, test["x"], test["target_sqrt_w"]))

    for name, (alpha, beta) in scales.items():
        coord = (q - alpha) / beta
        for degree in range(1, 7):
            for index, (own, other) in enumerate(modal_vectors):
                terms = tuple((tap, k) for tap in range(4) for k in range(degree + 1))
                matrix = _design(own, other, q, terms, slots, q_main=coord)
                raw, normalized = condition(matrix)
                domains.append(dict(coordinate=name, degree=degree, mode=("CM","DM")[index],
                                    rows=len(x), columns=matrix.shape[1],
                                    kappa_2_raw=raw, kappa_2_rms_normalized=normalized,
                                    monomial_rms=float(np.sqrt(np.mean(coord**(2*degree))))))
        coeff = coefficients[name]
        sparse_cross = np.zeros((2, 4), complex)
        sparse_cross[:, 0], sparse_cross[:, 3] = model.cross.T
        expanded = substitute(sparse_cross, alpha, beta)
        component_original_cross = max_component(np.r_[coeff.ravel(), model.cross.ravel()])
        component_expanded_cross = max_component(np.r_[coeff.ravel(), expanded.ravel()])
        if name == "q":
            component_expanded_cross = component_original_cross
        max_errors = {"mixed": 0., "expanded": 0.}
        poorly_spanned = []
        for mode, (own, other) in enumerate(modal_vectors):
            y = other*q**3
            sparse_cols = np.column_stack((other, other*coord**3))
            approx = sparse_cols @ np.linalg.lstsq(sparse_cols, y, rcond=None)[0]
            poorly_spanned.append(float(np.linalg.norm(y-approx) / np.linalg.norm(y)))

        for seed, z, _ in records:
            cc, dd, qq = state(*commands(z))
            expected = np.column_stack(model.predict(z))
            zz = (qq - alpha) / beta
            orig = []
            ex = []
            for t, (own, other) in enumerate(((cc, dd), (dd, cc))):
                dp = _design(own, other, qq, mt, slots, q_main=zz)
                orig.append(dp @ np.r_[coeff[t].ravel(), model.cross[t]])
                ex.append(dp[:, :len(mt)] @ coeff[t].ravel()
                          + other*np.polynomial.polynomial.polyval(zz, expanded[t]))
            for case, mode in (("mixed", orig), ("expanded", ex)):
                pair = np.column_stack((mode[0] + mode[1], mode[0] - mode[1]))
                error = float(np.max(abs(pair - expected)))
                max_errors[case] = max(max_errors[case], error)
                if error > 5e-13:
                    raise ArithmeticError(f"Coordinate equivalence failed for {name}/{seed}/{case}")
        numeric.append(dict(coordinate=name, alpha=alpha, beta=beta, train_state_min=float(coord.min()),
                            train_state_max=float(coord.max()),
                            max_component_original_cross=component_original_cross,
                            max_component_expanded_cross=component_expanded_cross,
                            independent_complex_parameters=main_count+model.cross.size,
                            stored_complex_original_cross=main_count+model.cross.size,
                            stored_complex_expanded_cross=(main_count+expanded.size if name != "q"
                                                           else main_count+model.cross.size),
                            float_max_drive_error_original_cross=max_errors["mixed"],
                            float_max_drive_error_expanded_cross=max_errors["expanded"],
                            relative_cross_feature_projection_error_cm=poorly_spanned[0],
                            relative_cross_feature_projection_error_dm=poorly_spanned[1]))

    rf = OPA()
    for seed, z, target in records[1:]:
        floating = np.column_stack(model.predict(z))
        for bits, frac in [(18, 12), (18, 14), (20, 14)]:
            ref = np.column_stack(model.predict_fixed(z, bits=bits, frac=frac)[:2])
            for name in ("q", "xi_full"):
                pred, stats = integer_replay(model, z, coefficients[name], name == "xi_full", bits, frac)
                if name == "q" and not np.array_equal(pred, ref):
                    raise ArithmeticError("Unchanged q replay differs from the frozen integer implementation")
                response = rf.forward(pred[:, 0], pred[:, 1])
                def nmse(estimate, reference):
                    return float(10*np.log10(np.mean(abs(estimate-reference)**2)
                                             /np.mean(abs(reference)**2)))
                iq_error = np.stack([(pred-ref).real, (pred-ref).imag], axis=-1)
                quantized.append(dict(seed=seed, coordinate=name, coefficient_bits=bits, fraction=frac,
                                      output_nmse_db=nmse(response["y"], target),
                                      drive_quantization_nmse_db=nmse(pred, floating),
                                      max_component_lsb_from_q=int(np.rint(np.max(abs(iq_error))*32768)),
                                      differing_iq_components_from_q=int(np.count_nonzero(iq_error)),
                                      unsafe_samples=int(np.count_nonzero(~response["safe"])),
                                      **stats))
    return domains, numeric, quantized


def comparison_tables():
    public_path = ARCHIVE / "input_snapshot" / "experiment2" / "comparison.json"
    cw_path = ARCHIVE / "input_snapshot" / "experiment1" / "comparison.json"
    int_path = ARCHIVE / "integer_bridge_results.json"
    public, cw, integer = map(read_json, (public_path, cw_path, int_path))
    joint = read_csv(RESULTS / "test_metrics.csv")
    current_fixed = read_csv(RESULTS / "fixed_point.csv")
    count = lambda group, key: int(sum(int(r[key]) for r in group))
    median = lambda group, key: float(np.median([float(r[key]) for r in group]))

    models = []
    for family, label in [("public_scs_only","Fixed calib."),("fir","2 x 2 FIR"),
                          ("paper_r0","R0"),("paper_r2","R2"),("paper_r4","R4"),
                          ("paper_r6","R6 budget"),("full_cmdm_64","Full CM/DM"),
                          ("cross_memory_112","Cross-memory")]:
        entry = public["summary"][family]
        records = [r for r in public["test_rows"] if r["family"]==family]
        assert len(records) == 3
        nmses = [r["nmse_db"] for r in records]
        acprs = [max(r["acpr_db"].values()) for r in records]
        np.testing.assert_allclose([np.median(nmses),np.median(acprs)],
                                   [entry["nmse_median_db"],entry["acpr_worst_median_db"]],
                                   rtol=1e-12)
        models.append(dict(protocol="archived_public_scs",model=label,
                           complex_coefficients=entry["complex_coefficients"],
                           nmse_median_db=float(np.median(nmses)),
                           nmse_min_db=min(nmses),nmse_max_db=max(nmses),
                           acpr_worst_median_dbc=float(np.median(acprs)),
                           acpr_min_dbc=min(acprs),acpr_max_dbc=max(acprs),
                           acpr_estimator="one periodic record FFT, 20 MHz adjacent channels"))
    for case, label, size in [("linear_equal_drive","Equal-amplitude uncorrected",0),
                              ("FIR_float","2 x 2 FIR",4),("M1_float","Memoryless R4",12),
                              ("R0_float","R0",32),("R2_float","R2",34),("R4_float","R4",36),
                              ("FULL_float","Full CM/DM",64)]:
        records = [r for r in joint if r["case"]==case]
        assert len(records) == 3
        nmses = [float(r["out_nmse_db"]) for r in records]
        acprs = [max(float(r[k]) for k in ("acpr_welch_left_dbc","acpr_welch_right_dbc"))
                 for r in records]
        models.append(dict(protocol="current_cold_opa",model=label,complex_coefficients=size,
                           nmse_median_db=float(np.median(nmses)),nmse_min_db=min(nmses),
                           nmse_max_db=max(nmses),acpr_worst_median_dbc=float(np.median(acprs)),
                           acpr_min_dbc=min(acprs),acpr_max_dbc=max(acprs),
                           acpr_estimator="windowed OFDM Welch, 20.88 MHz adjacent channels"))

    precisions = []
    for r in integer["summary"]:
        setup = r["group"]
        base = cw["summary"] if setup=="cw" else public["summary"]
        fp = base["paper_r4"]["nmse_median_db"]
        precisions.append(dict(protocol=f"archived_{setup}",coef_bits=r["coefficient_bits"],
                               fraction=r["fractional_bits"],float_nmse_db=fp,
                               fixed_nmse_db=r["nmse_median_db"],nmse_change_db=r["nmse_median_db"]-fp,
                               fixed_acpr_worst_dbc=r["acpr_worst_median_dbc"],
                               input_saturation=r["total_input_saturated_components"],
                               coefficient_clips=0,q_upper_clamp=r["total_q_upper_clamp_samples"],
                               horner_saturation=r["total_horner_saturated_components"],
                               cross_feature_saturation=r["total_residual_feature_saturated_components"],
                               accumulator_overflow=r["total_mode_accumulator_32bit_overflow_components"],
                               output_saturation=r["total_output_saturated_components"]))
    fp = median([r for r in joint if r["case"]=="R4_float"], "out_nmse_db")
    for bits, frac in [(12,8),(14,10),(18,12),(18,14),(20,14)]:
        name = f"R4_{bits}_{frac}"
        rf = [r for r in joint if r["case"]==name]
        fx = [r for r in current_fixed if r["case"]==name]
        nmse = median(rf, "out_nmse_db")
        acpr = float(np.median([max(float(r[k]) for k in ("acpr_welch_left_dbc",
                                                          "acpr_welch_right_dbc")) for r in rf]))
        precisions.append(dict(protocol="current_cold_opa",coef_bits=bits,fraction=frac,
                               float_nmse_db=fp,fixed_nmse_db=nmse,nmse_change_db=nmse-fp,
                               fixed_acpr_worst_dbc=acpr,input_saturation=count(fx,"input_saturation"),
                               coefficient_clips=count(fx,"coefficient_clipped_components"),
                               q_upper_clamp=count(fx,"q_upper_clamp_samples"),
                               horner_saturation=count(fx,"horner_saturation"),
                               cross_feature_saturation=count(fx,"feature_saturation"),
                               accumulator_overflow=count(fx,"accumulator_overflow"),
                               output_saturation=count(fx,"output_saturation")))
    provenance = {str(path.relative_to(JOINT.parent)):sha256(path.read_bytes()).hexdigest()
                  for path in (public_path, cw_path, int_path, RESULTS/"test_metrics.csv",
                               RESULTS/"fixed_point.csv",RESULTS/"R4.npz",
                               RESULTS/"training_data.npz",RESULTS/"run_manifest.json")}
    return models, precisions, provenance


def figure(conditions, models):
    qcolor, xicolor, ink = "#194b71", "#ac3f22", "#222222"
    plt.rcParams.update({"font.family":"serif","font.serif":["Times New Roman","STIXGeneral"],
                         "mathtext.fontset":"stix","pdf.fonttype":42,"font.size":8.5,
                         "axes.labelsize":8.5,"xtick.labelsize":8,"ytick.labelsize":8})
    fig, axs = plt.subplots(2, 2, figsize=(7.16, 4.7), layout="constrained")
    for i, ax in enumerate(axs.flat):
        ax.grid(axis="y", linewidth=.4, color=".85")
        ax.tick_params(direction="in", top=True, right=True)
        ax.set_title(f"({chr(97+i)})",loc="left",fontsize=9,pad=3)
    q = [r for r in conditions if r["coordinate"]=="q" and r["mode"]=="CM"]
    xi = [r for r in conditions if r["coordinate"]=="xi_full" and r["mode"]=="CM"]
    for group,name,color,marker in [(q,r"$q_c$",qcolor,"o"),(xi,r"$\xi=2q_c-1$",xicolor,"s")]:
        axs[0,0].semilogy([0]+[r["degree"] for r in group],
                          [1]+[r["monomial_rms"] for r in group],marker=marker,color=color,
                          markerfacecolor="white",label=name,lw=1.15,ms=4)
    axs[0,0].set(xlabel="Monomial degree", ylabel="RMS monomial magnitude",xticks=range(7))
    axs[0,0].legend(loc="upper right",frameon=False)
    for coord,color,short in [("q",qcolor,r"$q_c$"),("xi_full",xicolor,r"$\xi$")]:
        for mode,mark,line in [("CM","o","-"),("DM","s","--")]:
            group=[r for r in conditions if r["coordinate"]==coord and r["mode"]==mode]
            axs[0,1].semilogy([r["degree"] for r in group],
                              [r["kappa_2_rms_normalized"] for r in group],
                              color=color,marker=mark,ls=line,label=f"{short}, {mode}",
                              lw=1.1,ms=4,mfc="white")
    axs[0,1].set(xlabel="Main polynomial degree",ylabel=r"RMS-scaled $\kappa_2(\Phi)$",
                 xticks=range(1,7))
    axs[0,1].legend(loc="upper left",bbox_to_anchor=(.05,.99),ncol=2,frameon=False,
                    handlelength=1.45,columnspacing=.7)

    history=[r for r in models if r["protocol"]=="archived_public_scs"
             and r["model"] not in ("Fixed calib.","R6 budget")]
    for ax,k,lo,hi,label in [(axs[1,0],"nmse_median_db","nmse_min_db","nmse_max_db","Output NMSE (dB)"),
                              (axs[1,1],"acpr_worst_median_dbc","acpr_min_dbc","acpr_max_dbc",
                               "Worst-side ACPR (dBc)")]:
        for row in history:
            place,value=row["complex_coefficients"],row[k]
            is_r4 = row["model"]=="R4"
            ax.errorbar(place,value,yerr=[[value-row[lo]],[row[hi]-value]],
                        color=xicolor if is_r4 else ink,fmt="D" if is_r4 else "o",
                        markersize=4.7 if is_r4 else 3.8,mfc="white",lw=.9,capsize=2)
            offsets = {"2 x 2 FIR":(1,6),"R0":(4,-1),"R2":(-8,-8),"R4":(7,6),
                       "Full CM/DM":(2,16),"Cross-memory":(-2,7)}
            dx,dy=offsets[row["model"]]
            ax.annotate("FIR" if row["model"]=="2 x 2 FIR" else row["model"],
                        (place,value),xytext=(dx,dy),textcoords="offset points",
                        ha="right" if dx<0 else "left",va="center",fontsize=7.5)
        ax.set(xlabel="Active complex coefficients",ylabel=label,xlim=(-3,121),
               xticks=[0,16,32,48,64,80,96,112])
        limits=ax.get_ylim()
        ax.set_ylim(limits[0]-1.4,limits[1]+1.4)
    fig.savefig(PAPER/"figures"/"fig05_operator_conditioning.pdf")
    fig.savefig(PAPER/"figures"/"fig05_operator_conditioning.png",dpi=600)
    plt.close(fig)


def main():
    data=PAPER/"data"
    data.mkdir(parents=True,exist_ok=True)
    (PAPER/"figures").mkdir(parents=True,exist_ok=True)
    conditions, coordinates, replay = affine_study()
    models, precision, provenance = comparison_tables()
    for filename, rows in [("conditioning",conditions),("coordinates",coordinates),
                           ("affine_integer",replay),("model_comparison",models),
                           ("fixed_precision",precision)]:
        write_csv(data/f"operator_{filename}.csv",rows)
    (data/"operator_source_sha256.json").write_text(json.dumps(provenance,indent=2)+"\n",
                                                     encoding="utf-8")
    figure(conditions, models)
    print(f"Exported {len(conditions)} conditioning cases, {len(replay)} integer replay cases, "
          f"{len(models)} model entries and {len(precision)} precision entries")


if __name__ == "__main__":
    main()
