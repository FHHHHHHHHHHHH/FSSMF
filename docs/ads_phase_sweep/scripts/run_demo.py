"""Run SSMF -> ADS OPA -> flat channel -> existing rectifier, in physical W."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from opa_angle_model import ADSAnglePAModel
from rectifier_model import NonlinearRectifierModel
import ssmf

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = STUDY.parents[1]
BUILD = REPO / "build/ads_phase_sweep"
DEFAULT_DATASET = STUDY / "data/final_version_outphasing_from_v8_3.5G.ds"


def commands(samples, theta_center=50., theta_swing=12.):
    t = 2*np.pi*np.arange(samples)/samples
    theta = np.deg2rad(theta_center + theta_swing*np.cos(t))
    common = .08*np.sin(t)
    return .5*np.exp(1j*(common+theta)), .5*np.exp(1j*(common-theta))


def chain(pa, rectifier, w1, w2, channel_gain, extra_tx_dc_w=0.):
    y_tx, pdc, theta = pa.from_phase_commands(w1, w2)
    y_rx = np.sqrt(channel_gain)*y_tx
    receive_dbm = 10*np.log10(1000*abs(y_rx)**2)
    if receive_dbm.min() < -50 or receive_dbm.max() > 40:
        raise ValueError("Receive waveform is outside the existing rectifier curve range")
    eta_rect, pdc_rx, prf_rx = rectifier.harvest_from_waveform(y_rx)
    pdc_pa, prf_tx = float(np.mean(pdc)), float(np.mean(abs(y_tx)**2))
    total = pdc_pa + extra_tx_dc_w
    metrics = {
        "pa_dc_w": pdc_pa, "tx_rf_w": prf_tx, "rx_rf_w": prf_rx,
        "rx_dc_w": pdc_rx, "tx_dc_with_optional_overhead_w": total,
        "extra_tx_dc_w": extra_tx_dc_w,
        "eta_pa": prf_tx/pdc_pa, "eta_channel": prf_rx/prf_tx,
        "eta_rectifier": eta_rect, "eta_dc_to_dc": pdc_rx/pdc_pa,
        "eta_pa_times_eh": (prf_tx/pdc_pa)*eta_rect,
        "eta_pa_times_eh_percent": 100*(prf_tx/pdc_pa)*eta_rect,
        "eta_dc_to_dc_percent": 100*pdc_rx/pdc_pa,
        "eta_with_optional_overhead": pdc_rx/total,
        "vdc_equivalent_v": float(np.sqrt(pdc_rx*rectifier.rl_ohm)),
        "theta_min_deg": float(theta.min()), "theta_max_deg": float(theta.max()),
        "tx_papr_db": float(10*np.log10(np.max(abs(y_tx)**2)/prf_tx)),
    }
    if not (0 <= pdc_rx <= prf_rx <= prf_tx <= pdc_pa):
        raise ValueError("Power chain failed its passive-power check")
    np.testing.assert_allclose(metrics["eta_dc_to_dc"],
        metrics["eta_pa"]*metrics["eta_channel"]*metrics["eta_rectifier"], rtol=1e-12)
    return metrics, {"branch1": w1, "branch2": w2, "theta_deg": theta,
                     "tx_sqrt_w": y_tx, "rx_sqrt_w": y_rx, "pa_dc_w": pdc}


def plot_result(pa, cases, waves, sample_rate, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True)
    theta = pa.curves["theta_deg"]
    axes[0, 0].plot(theta, pa.curves["Pdel_W"], label="RF load power")
    axes[0, 0].plot(theta, pa.curves["Pdc"], label="PA supply power")
    axes[0, 0].set(xlabel="ADS sweep angle (deg)", ylabel="Power (W)", title="Read directly from the ADS dataset")
    time_ms = 1000*np.arange(len(waves["ssmf"]["theta_deg"]))/sample_rate
    for name, color in (("bypass", "#64748b"), ("ssmf", "#087e8b")):
        axes[0, 1].plot(time_ms, waves[name]["theta_deg"], label=name, color=color)
        axes[1, 0].plot(time_ms, 1e6*abs(waves[name]["rx_sqrt_w"])**2, label=name, color=color)
    axes[0, 1].set(xlabel="Time (ms)", ylabel="Applied sweep angle (deg)", title="SSMF + explicit phase-only adapter")
    axes[1, 0].set(xlabel="Time (ms)", ylabel="Received RF power (uW)", title="Physical channel scaling; no RF renormalization")
    categories = ["PA DC", "TX RF", "RX RF", "RX DC"]
    keys = ["pa_dc_w", "tx_rf_w", "rx_rf_w", "rx_dc_w"]
    xx = np.arange(4)
    for j, (name, color) in enumerate((("bypass", "#64748b"), ("ssmf", "#087e8b"))):
        axes[1, 1].bar(xx+(j-.5)*.35, [cases[name][k] for k in keys], width=.35, label=name, color=color)
    axes[1, 1].set_xticks(xx, categories)
    axes[1, 1].set(yscale="log", ylabel="Average power (W, log scale)", title="Supply-to-receiver power chain")
    for ax in axes.flat:
        ax.grid(True, alpha=.2)
        ax.legend(fontsize=8)
    fig.suptitle("SSMF / OPA / rectifier: minimum end-to-end demo", fontsize=15)
    fig.savefig(output, dpi=160)
    plt.close(fig)


def run(dataset=DEFAULT_DATASET, output=None, samples=4096, distance_m=1., sample_rate=1e6, extra_tx_dc_w=0., make_plot=True):
    if samples < 16 or distance_m <= 0 or sample_rate <= 0 or extra_tx_dc_w < 0:
        raise ValueError("Invalid demo parameters")
    output = Path(output or BUILD / "demo").resolve()
    output.mkdir(parents=True, exist_ok=True)
    pa, rectifier = ADSAnglePAModel(dataset), NonlinearRectifierModel()
    channel_gain = (299792458. / pa.carrier_hz / (4*np.pi*distance_m))**2
    if channel_gain > 1:
        raise ValueError("Invalid free-space channel gain")
    u1, u2 = commands(samples)
    model = ssmf.default_model()
    raw = ssmf.evaluate(u1, u2, model, folded=True)
    parallel = ssmf.evaluate(u1, u2, model, folded=False)
    folded_error = float(max(np.max(abs(a-b)) for a, b in zip(raw, parallel)))
    np.testing.assert_allclose(raw, parallel, rtol=1e-12, atol=1e-12)
    w1, w2 = ssmf.phase_only_adapter(*raw)
    cases, waves = {}, {}
    for name, pair in (("bypass", (u1, u2)), ("ssmf", (w1, w2))):
        cases[name], waves[name] = chain(pa, rectifier, *pair, channel_gain, extra_tx_dc_w)
    c, d, q = ssmf.states(u1, u2)
    result = {
        "scope": "Quasi-static phase-trajectory demo with illustrative unoptimized SSMF coefficients.",
        "dataset": pa.audit,
        "configuration": {"samples": samples, "sample_rate_hz": sample_rate, "distance_m": distance_m,
            "channel_power_gain": channel_gain, "channel_power_gain_db": float(10*np.log10(channel_gain)),
            "antenna_gains_dbi": [0, 0], "eh_power_fraction": 1.,
            "ssmf_complex_coefficient_slots": 36, "ssmf_active_complex_coefficients": int(np.count_nonzero(model["main"])+np.count_nonzero(model["cross"])),
            "theta_scan_mapping": "ADS theta = half principal relative command phase (demo convention)",
            "rectifier": "Existing 915 MHz NonlinearRectifierModel used as a static abstract surrogate at 3.5 GHz; not a retuned circuit.",
            "dc_denominator": "ADS simulated PA supply; digital/driver power absent unless --extra-tx-dc-w supplied."},
        "verification": {"folded_parallel_max_error": folded_error,
            "state_complementarity_max_error": float(np.max(abs(q+4*abs(d)**2-1))),
            "raw_ssmf_branch_magnitude_min": float(min(np.min(abs(raw[0])), np.min(abs(raw[1])))),
            "raw_ssmf_branch_magnitude_max": float(max(np.max(abs(raw[0])), np.max(abs(raw[1])))),
            "projected_branch_magnitude_max_error": float(max(np.max(abs(abs(w1)-.5)), np.max(abs(abs(w2)-.5)))),
            "power_factorization_passed": True},
        "cases": cases,
    }
    source_files = [Path(__file__).resolve(), *(HERE / name for name in
                    ("ssmf.py", "ads_dataset_reader.py", "opa_angle_model.py", "rectifier_model.py"))]
    result["source_sha256"] = {p.relative_to(REPO).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files}
    (output/"results.json").write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    np.savez_compressed(output/"waveforms.npz", **{f"{name}_{k}": v for name, wave in waves.items() for k, v in wave.items()},
                        command1=u1, command2=u2, q=q, raw_ssmf1=raw[0], raw_ssmf2=raw[1],
                        main_coefficients=model["main"], cross_coefficients=model["cross"])
    with (output/"opa_sweep.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["theta_deg", "pout_w", "pdc_w", "de_percent", "vload_real_v", "vload_imag_v"])
        for i, th in enumerate(pa.theta):
            v = pa.curves["vload_v"][i]
            writer.writerow([th, pa.curves["Pdel_W"][i], pa.curves["Pdc"][i], pa.curves["DE"][i], v.real, v.imag])
    if make_plot:
        plot_result(pa, cases, waves, sample_rate, output/"demo_overview.png")
    print("Case       PA DC (W)   TX RF (W)   RX RF (uW)  RX DC (uW)  PA eff (%)  EH eff (%)  PA*EH (%)  DC/DC (%)")
    for name, r in cases.items():
        print(f"{name:9s} {r['pa_dc_w']:10.6f} {r['tx_rf_w']:11.6f} {r['rx_rf_w']*1e6:11.4f} {r['rx_dc_w']*1e6:11.4f} "
              f"{r['eta_pa']*100:11.4f} {r['eta_rectifier']*100:11.4f} {r['eta_pa_times_eh_percent']:10.4f} {r['eta_dc_to_dc_percent']:10.7f}")
    print(f"ADS power checks passed; folded/parallel max error={folded_error:.3e}")
    print(f"Results: {output}")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, default=DEFAULT_DATASET)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--samples", type=int, default=4096)
    parser.add_argument("--distance-m", type=float, default=1.)
    parser.add_argument("--sample-rate", type=float, default=1e6)
    parser.add_argument("--extra-tx-dc-w", type=float, default=0.)
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    run(args.dataset, args.output, args.samples, args.distance_m, args.sample_rate, args.extra_tx_dc_w, not args.no_plot)
