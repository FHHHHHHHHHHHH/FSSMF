"""Run the cold quasi-static OPA, R4 direct learner, power budgets and held-out checks."""
import argparse
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

# Keep the fitted coefficient file reproducible across replays of this script.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import scipy

from audit_model import run_audit
from energy_budget import current_budget, match_load
from experiment import ACTIVE, FFT, FS, export_csv, metrics, waveform
from hardware_evidence import profile
from pointwise_reference import run_pointwise
from rf_model import OPA
from sources.rectifier_model import NonlinearRectifierModel
from ssmf_operator import commands, fit_operator
from trajectory import search
from verify_operator import verify as verify_arithmetic


HERE = Path(__file__).resolve().parent
TEST_SEEDS = (8101, 8102, 8103)
RIDGES = (1e-8, 1e-5, 1e-3, 1e-2)


def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False,
                               default=lambda v: v.item()), encoding="utf-8")


def prepare(out, args, rf):
    # Calibration power distribution, identification and validation are independent.
    calibration = waveform(7301, 4)
    validation = waveform(7302, 3)
    refs, rows, envelope = search(rf, calibration, args.peak_w, args.driver_eta)
    export_csv(out/"drive_law_search.csv", rows)
    grid = envelope["radius"]
    trajectory_rows = []
    for name, inv in refs.items():
        w1, w2 = inv.drives(grid)
        result = rf.forward(w1, w2)
        if not np.all(result["safe"]):
            raise ArithmeticError("interpolated inverse is outside the OPA voltage domain")
        for i, radius in enumerate(grid):
            trajectory_rows.append(dict(reference=name, radius=radius, target_rf_w=args.peak_w*radius**2,
                pin1_w=result["pin1_w"][i], pin2_w=result["pin2_w"][i],
                phi1_minus_phi2_deg=np.rad2deg(np.angle(w1[i]*w2[i].conj())) if w1[i]*w2[i] else None,
                w1_re=w1[i].real, w1_im=w1[i].imag, w2_re=w2[i].real, w2_im=w2[i].imag,
                tx_rf_w=result["p_out_w"][i], pa_dc_w=result["p_dc_w"][i],
                de_pct=result["de_pct"][i], pae_pct=result["pae_pct"][i], min_vds_v=result["vds_min_v"][i],
                min_family_pa_dc_w=envelope["min_family_pa_dc_w"][i],
                min_family_pa_driver_dc_w=envelope["min_family_pa_driver_dc_w"][i]))
    export_csv(out/"reference_trajectories.csv", trajectory_rows)
    rng = np.random.default_rng(7303)
    # Include independently shuffled radii spanning the supported interval, plus OFDM-like radii.
    radius = np.r_[rng.uniform(0, 1, 4096), rng.choice(np.abs(calibration), 4096)]
    rng.shuffle(radius)
    train = radius * np.exp(1j*rng.uniform(-np.pi, np.pi, len(radius)))
    labels = refs["min_supply"].drives(train)
    np.savez_compressed(out/"training_data.npz", calibration=calibration, validation=validation,
                        x=train, w1=labels[0], w2=labels[1])
    models, validation_rows = {}, []
    for case in ("R4", "balanced_R4", "FIR", "M1", "R0", "R2", "FULL"):
        balanced = case == "balanced_R4"
        structure = "R4" if balanced else case
        ref = refs["balanced" if balanced else "min_supply"]
        targets = ref.drives(train) if balanced else labels
        best = None
        for ridge in RIDGES:
            model = fit_operator(train, *targets, structure=structure, ridge=ridge)
            if structure == "R4":
                w1, w2, stats = model.predict_fixed(validation, bits=18, frac=14)
                saturation = sum(stats[k] for k in ("coefficient_clipped_components", "output_saturation",
                                                      "horner_saturation", "accumulator_overflow"))
            else:
                w1, w2 = model.predict(validation)
                saturation = 0
            y = rf.forward(w1,w2)
            err = np.mean(abs(y["y"]-np.sqrt(args.peak_w)*validation)**2)/np.mean(args.peak_w*abs(validation)**2)
            unsafe = np.count_nonzero(~y["safe"] | (np.maximum(y["pin1_w"],y["pin2_w"]) > 1+1e-10))
            score = (int(unsafe), int(saturation > 0), err)
            validation_rows.append(dict(model=case, ridge=ridge, coefficient_count=model.coefficient_count,
                evaluation="18/14" if structure=="R4" else "float", unsafe_or_overdrive=unsafe,
                saturation_count=saturation, out_nmse_db=10*np.log10(err)))
            if best is None or score < best[0]:
                best = (score, model)
        models[case] = best[1]
        models[case].save(out/(case+".npz"))
        if case == "R4":
            if best[0][0] or best[0][1]:
                raise ValueError("validation found no safe unsaturated R4 18/14 candidate")
            test = waveform(TEST_SEEDS[0], args.symbols)
            w1, w2, _ = models[case].predict_fixed(test, bits=18, frac=14)
            np.savez_compressed(out/"rtl_input.npz", x=test, w1=w1, w2=w2)
            print("R4 coefficients and held-out RTL input ready", flush=True)
    export_csv(out/"validation_scores.csv", validation_rows)
    return refs, models, sum(r["feasible"] for r in rows), len(rows)


def evaluate(out, args, rf, refs, models):
    rect = NonlinearRectifierModel()
    sample_rows, fixed_rows, energy_rows = [], [], []
    for seed in TEST_SEEDS:
        x = waveform(seed, args.symbols)
        target = np.sqrt(args.peak_w) * x
        ref = refs["min_supply"].drives(x)
        record = {"x": x, "target_sqrt_w": target}
        results = {}

        def case(name, drives, reference=ref):
            response = rf.forward(*drives)
            row = metrics(x, target, drives, reference, response, rect, args.loss_db, args.driver_eta)
            row = {"seed": seed, "case": name, **row}
            results[name] = row
            sample_rows.append(row)
            if name in ("balanced_inverse", "supply_inverse", "R4_float", "R4_18_14", "balanced_rx_matched"):
                record[name+"_w1"], record[name+"_w2"] = drives
                for key in ("y", "p_in_w", "p_dc_w", "p_out_w", "vds_min_v", "safe"):
                    record[name+"_"+key] = response[key]
            return row

        balanced = refs["balanced"]
        bw = balanced.drives(x)
        # Direct equal-amplitude drive with one full-scale phase/gain calibration.
        peak_drives = balanced.drives(np.array([1.0]))
        case("linear_equal_drive", tuple(w.item()*x for w in peak_drives), bw)
        case("balanced_inverse", bw, bw)
        pa_pair = refs["min_pa"].drives(x)
        case("pa_inverse", pa_pair, pa_pair)
        case("supply_inverse", ref)
        for name, model in models.items():
            case(name+"_float", model.predict(x), bw if name=="balanced_R4" else ref)
        bpair = models["balanced_R4"].predict_fixed(x, bits=18, frac=14)
        case("balanced_R4_18_14", bpair[:2], bw)
        m = models["R4"]
        u1, u2 = commands(x)
        c, d = (u1+u2)/2, (u1-u2)/2
        conservation = np.max(abs(4*abs(c)**2 + 4*abs(d)**2-1))
        float_delta = np.max(abs(np.asarray(m.predict(x))-np.asarray(m.predict(x, independent=True))))
        for bits, frac in ((12,8), (14,10), (18,14), (18,12), (20,14)):
            parallel = m.predict_fixed(x, bits=bits, frac=frac)
            folded = m.predict_fixed(x, bits=bits, frac=frac, folded=True)
            independent = m.predict_fixed(x, bits=bits, frac=frac, independent=True)
            independent_fold = m.predict_fixed(x, bits=bits, frac=frac, independent=True, folded=True)
            mismatch = np.count_nonzero(np.asarray(parallel[:2]) != np.asarray(folded[:2]))
            ad = np.count_nonzero(np.asarray(independent[:2]) != np.asarray(independent_fold[:2]))
            if mismatch or ad or float_delta>1e-10 or conservation>1e-12:
                raise ArithmeticError("SSMF arithmetic equivalence failed")
            name = f"R4_{bits}_{frac}"
            case(name, folded[:2])
            fixed_rows.append(dict(seed=seed,case=name,coeff_bits=bits,coeff_frac=frac,
                bc_mismatched_complex_words=mismatch, ad_mismatched_complex_words=ad,
                max_complement_error=conservation, independent_float_drive_max_error=float_delta,
                **folded[2]))
        chosen = results["R4_18_14"]
        if chosen["unsafe_samples"] or chosen["overdrive_samples"]:
            raise ValueError("held-out R4 outside calibrated model domain")
        # Diagnostic counterfactual: adjust only the baseline command until the receiver
        # produces the same mean load DC as deployed R4. Never used to train/select R4.
        gain = 10**(-args.loss_db/10)
        factor = match_load(rf, rect, balanced, x, gain, chosen["rx_dc_w"])
        matched = balanced.drives(factor*x)
        match = case("balanced_rx_matched", matched, matched)
        if not np.isclose(match["rx_dc_w"], chosen["rx_dc_w"], rtol=1e-7):
            raise ArithmeticError("matched-load root failed")
        record["balanced_rx_matched_command_scale"] = factor
        np.savez_compressed(out/f"waveforms_{seed}.npz", **record)
        for mode in ("low","high"):
            for arch in ("B","C"):
                hw = profile("M4K3S2_q18",arch,mode)
                # Historical power is used only as an explicit scenario in this file.
                for name in ("balanced_rx_matched","balanced_R4_18_14","R4_18_14"):
                    row = results[name]
                    core = 0.0 if name=="balanced_rx_matched" else hw["dynamic_w"]
                    modeled_supply = row["pa_dc_w"] + row["driver_dc_w"] + core + args.common_w
                    energy_rows.append(dict(seed=seed,case=name,architecture=arch,rate=mode,
                        sample_rate_hz=hw["sample_rate_hz"],arch_power_source="historical_SAIF",
                        common_w=args.common_w,pa_dc_w=row["pa_dc_w"],driver_dc_w=row["driver_dc_w"],
                        core_dyn_w=core,modeled_supply_w=modeled_supply,rx_dc_w=row["rx_dc_w"],
                        eta_dc_to_dc_pct=100*row["rx_dc_w"]/modeled_supply,
                        source_j_per_rx_mj=.001*modeled_supply/row["rx_dc_w"],
                        matched_command_scale=factor if name=="balanced_rx_matched" else 1.0))
    export_csv(out/"test_metrics.csv", sample_rows)
    export_csv(out/"fixed_point.csv", fixed_rows)
    export_csv(out/"energy_historical.csv", energy_rows)
    return sample_rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE/"results")
    p.add_argument("--peak-w", type=float, default=20.0)
    p.add_argument("--driver-eta", type=float, default=0.40)
    p.add_argument("--loss-db", type=float, default=40.0, help="fixed link power attenuation")
    p.add_argument("--common-w", type=float, default=0.0, help="additional common TX input watts")
    p.add_argument("--symbols", type=int, default=4)
    p.add_argument("--rtl", action="store_true", help="rerun XSim and Vivado on the included routed B/C checkpoints")
    p.add_argument("--vivado", type=Path, default=Path("E:/Xilinx/Vivado/2020.2"))
    a = p.parse_args()
    if (not np.all(np.isfinite([a.peak_w,a.driver_eta,a.loss_db,a.common_w]))
            or not (a.peak_w>0 and 0<a.driver_eta<=1 and a.loss_db>=0 and a.common_w>=0 and a.symbols>=1)):
        p.error("invalid peak, efficiency, path attenuation, supply or record length")
    if a.rtl and a.symbols * FFT < 2176:
        p.error("--rtl requires at least three 1024-sample OFDM symbols")
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    rf = OPA()
    run_audit(out)
    dump(out/"operator_regression.json", verify_arithmetic())
    refs, models, feasible, total = prepare(out, a, rf)
    run_pointwise(out, rf, refs, a.peak_w, a.driver_eta)
    rows = evaluate(out, a, rf, refs, models)
    manifest = dict(peak_target_w=a.peak_w, driver_eta=a.driver_eta, path_loss_db=a.loss_db,
        common_w=a.common_w, symbols=a.symbols, phase_grid=128, sample_rate_hz=FS,
        fft=FFT, active_tones=ACTIVE, calibration_seed=7301,validation_seed=7302,
        train_seed=7303,test_seeds=TEST_SEEDS,
        searched_laws=total, feasible_laws=feasible, selected_laws={k:asdict(v.law) for k,v in refs.items()},
        models={k:dict(coefficient_count=v.coefficient_count,ridge=v.ridge) for k,v in models.items()},
        rows=len(rows),numpy=np.__version__,scipy=scipy.__version__)
    paths = sorted(HERE.glob("*.py"))+sorted((HERE/"sources").glob("*.py"))
    manifest["source_sha256"] = {q.relative_to(HERE).as_posix(): hashlib.sha256(q.read_bytes()).hexdigest()
                                 for q in paths}
    dump(out/"run_manifest.json",manifest)
    if a.rtl:
        subprocess.run([sys.executable, "-B", str(HERE/"run_rtl.py"), "--results", str(out),
                        "--vivado", str(a.vivado)], check=True)
    current_budget(out, manifest)
    from report import write_report
    write_report(out)
    print(f"Saved {len(rows)} test cases and their inputs in {out}")


if __name__ == "__main__":
    main()
