"""Basic OFDM versus equivalent Work3 A/B/C/D DPD, using the ADS OPA.

The paper's LS inverse + EVM-limited backoff-selection idea is adapted to a
phase-only OPA trajectory. This is not a reproduction of its SSPA numbers.
Old Work3 vectorless power reports are retained as separate hardware evidence.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
from opa_angle_model import ADSAnglePAModel
from rectifier_model import NonlinearRectifierModel
from run_demo import BUILD, DEFAULT_DATASET, HERE, REPO, chain, commands
import ssmf

ARCHITECTURES = {
    "A": (True, False, "独立状态并行"),
    "B": (False, False, "共享状态并行"),
    "C": (False, True, "共享状态折叠 SSMF"),
    "D": (True, True, "独立状态折叠"),
}
N_CARRIERS, OVERSAMPLING = 512, 4
FFT_SIZE = N_CARRIERS * OVERSAMPLING


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ofdm(symbols=16, seed=20261022):
    """512 occupied QPSK carriers, DC null, 4x oversampling, no CP/window."""
    rng = np.random.default_rng(seed)
    bins = np.r_[np.arange(-256, 0), np.arange(1, 257)]
    constellation = np.exp(1j*(np.pi/4+np.pi/2*rng.integers(0, 4, (symbols, N_CARRIERS))))
    spectrum = np.zeros((symbols, FFT_SIZE), complex)
    spectrum[:, bins % FFT_SIZE] = constellation
    waveform = np.fft.ifft(spectrum, axis=1) * FFT_SIZE/np.sqrt(N_CARRIERS)
    return waveform.ravel()


def phase_commands(theta_deg, phase):
    theta = np.deg2rad(theta_deg)
    return .5*np.exp(1j*(phase+theta)), .5*np.exp(1j*(phase-theta))


class OPATrajectory:
    """Explicit demo map r=sin(theta), 0<=theta<=75 deg, fixed RF drive.

    The measured ADS output has a nonzero floor. Inverse targets are clipped
    to that floor, never extended with an invented zero-output point.
    """
    def __init__(self, pa):
        self.pa = pa
        peak = int(np.argmax(pa.curves["Pdel_W"]))
        mask = (pa.theta >= 0) & (pa.theta <= pa.theta[peak])
        self.theta = pa.theta[mask]
        self.power = pa.curves["Pdel_W"][mask]
        if np.any(np.diff(self.power) <= 0):
            raise ValueError("Expected a strictly monotone positive-angle ADS branch")
        self.limit = float(self.theta[-1])
        self.rmax = float(np.sin(np.deg2rad(self.limit)))
        self.gain = float(np.sqrt(self.power[-1])/self.rmax)

    def command(self, waveform, backoff_db):
        # Backoff describes the virtual SCS command, not varying RF source Pin.
        amplitude = abs(waveform)*self.rmax*10**(-backoff_db/20)
        r = np.minimum(amplitude, self.rmax)
        theta = np.degrees(np.arcsin(r))
        return phase_commands(theta, np.angle(waveform)), {
            "command_peak_clipped_fraction": float(np.mean(amplitude > self.rmax)),
            "command_backoff_db": float(backoff_db),
        }

    def inverse_reference(self, u1, u2):
        theta = .5*np.angle(u1*np.conj(u2))
        phase = np.angle(u1*np.exp(-1j*theta))
        desired_power = (self.gain*np.sin(theta))**2
        target = np.clip(desired_power, self.power[0], self.power[-1])
        inverse_theta = np.interp(target, self.power, self.theta)
        phase_error = np.interp(inverse_theta, self.pa.theta, self.pa.phase)
        return phase_commands(inverse_theta, phase-phase_error), {
            "target_below_ads_floor_fraction": float(np.mean(desired_power < self.power[0])),
            "target_above_ads_peak_fraction": float(np.mean(desired_power > self.power[-1])),
        }

    def adapt(self, raw):
        w1, w2 = ssmf.phase_only_adapter(*raw)
        theta = np.degrees(.5*np.angle(w1*np.conj(w2)))
        common = np.angle(w1*np.exp(-.5j*np.angle(w1*np.conj(w2))))
        clipped = np.clip(theta, 0., self.limit)
        return phase_commands(clipped, common), {
            "phase_adapter_angle_clipped_fraction": float(np.mean(abs(theta-clipped) > 1e-10)),
            "raw_branch_magnitude_min": float(min(np.min(abs(raw[0])), np.min(abs(raw[1])))),
        }


def fit_dpd(trajectory, count=16384, seed=20261020):
    """LS fit of the physically feasible inverse into the existing R4 layout.

    Training uses independent, uniform amplitudes and phases across the whole
    command domain. Work3's modal gains are cubic; 4 taps + 2 cross slots/mode.
    Coefficients are fitted once, then reused in all backoff/architecture cases.
    """
    rng = np.random.default_rng(seed)
    r = rng.uniform(0, trajectory.rmax, count)
    u1, u2 = phase_commands(np.degrees(np.arcsin(r)), rng.uniform(-np.pi, np.pi, count))
    target, inverse_stats = trajectory.inverse_reference(u1, u2)
    c, d, q = ssmf.states(u1, u2)
    target_modes = ((target[0]+target[1])/2, (target[0]-target[1])/2)
    modes = (c, d)
    model = ssmf.default_model(identity=True)
    model["slots"] = [(0, 0), (0, 3)]
    diagnostics = []
    for t in (0, 1):
        columns = [np.roll(modes[t]*q**k, m) for m in range(4) for k in range(4)]
        columns += [np.roll(modes[1-t]*q**k, m) for m, k in model["slots"]]
        matrix = np.column_stack(columns)
        scale = np.sqrt(np.mean(abs(matrix)**2, axis=0))
        normalized = matrix/scale
        # Augmented ridge LS avoids a normal-equation inverse.
        regularizer = 1e-10
        lhs = np.vstack((normalized, np.sqrt(count*regularizer)*np.eye(18)))
        rhs = np.r_[target_modes[t], np.zeros(18, complex)]
        solution, _, rank, singular = np.linalg.lstsq(lhs, rhs, rcond=None)
        coefficients = solution/scale
        model["main"][t] = coefficients[:16].reshape(4, 4)
        model["cross"][t] = coefficients[16:]
        diagnostics.append({"rank": int(rank), "condition_number_regularized": float(singular[0]/singular[-1]),
            "modal_fit_nmse_db": float(10*np.log10(np.mean(abs(matrix@coefficients-target_modes[t])**2)/np.mean(abs(target_modes[t])**2)))})
    return model, {"samples": count, "seed": seed, "ridge": regularizer,
                   "modal_diagnostics": diagnostics, **inverse_stats}


def signal_metrics(reference, y, sample_rate=1e6):
    # Best constant complex gain removes only gain/phase, not nonlinear error.
    gain = np.vdot(reference, y)/np.vdot(reference, reference)
    evm = np.sqrt(np.mean(abs(y-gain*reference)**2)/np.mean(abs(gain*reference)**2))
    blocks = y.reshape(-1, FFT_SIZE)
    psd = np.mean(abs(np.fft.fft(blocks, axis=1))**2, axis=0)
    bins = np.fft.fftfreq(FFT_SIZE)*FFT_SIZE
    inband = abs(bins) <= 256
    left = (bins >= -768) & (bins < -256)
    right = (bins > 256) & (bins <= 768)
    main = float(np.sum(psd[inband]))
    adjacent = max(float(np.sum(psd[left])), float(np.sum(psd[right])))
    return {"waveform_evm_percent": float(100*evm),
            "acpr_worst_dbc": float(10*np.log10(max(adjacent/main, 1e-30))),
            "inband_rf_fraction": float(main/np.sum(psd)),
            "occupied_bandwidth_hz": sample_rate/OVERSAMPLING}


def hardware_evidence():
    """Parse the historical routed reports carried in the project archive."""
    archive = REPO / "Co_test/data/hardware_reports.zip"
    archive_name = archive.relative_to(REPO).as_posix()
    prefix = "Work3_DPD/1015/hardware"
    summary_member = f"{prefix}/four_group_results.json"
    labels = {"dynamic_w": "Dynamic (W)", "device_static_w": "Device Static (W)",
              "ooc_total_on_chip_w": "Total On-Chip Power (W)"}
    rows = {}
    with ZipFile(archive) as reports:
        summary_bytes = reports.read(summary_member)
        summary = json.loads(summary_bytes.decode("utf-8-sig"))
        for arch in ARCHITECTURES:
            member = f"{prefix}/reports/experiment3/{arch}/power_estimate.rpt"
            raw_report = reports.read(member)
            contents = raw_report.decode("utf-8")
            row = {"source": f"{archive_name}::{member}",
                   "sha256": hashlib.sha256(raw_report).hexdigest()}
            for key, label in labels.items():
                match = re.search(r"\|\s*"+re.escape(label)+r"\s*\|\s*([\d.]+)", contents)
                if not match:
                    raise ValueError(f"Missing {label} in {member}")
                row[key] = float(match.group(1))
            resources = summary["architectures"][arch]
            for key in ("dsp", "lut", "ff", "target_clock_mhz", "nominal_sample_rate_msps_per_branch"):
                row[key] = resources[key]
            row["activity_file"] = "none; vectorless estimate"
            row["whole_rfsoc_or_board_power_w"] = None
            rows[arch] = row
    return {"scope": "Existing routed OOC DPD core, Vivado 2020.2, xczu28dr, vectorless Medium confidence. Excludes RFDC, PS, OFDM/SCS, phase adapter, DDR and board power.",
            "summary_source": f"{archive_name}::{summary_member}",
            "summary_sha256": hashlib.sha256(summary_bytes).hexdigest(), "architectures": rows,
            "comparison_sample_rate_warning": "Old hardware: 737.28 MS/s; current envelope demo: 1 MS/s. Do not transfer watt estimates to the new demo as measured total RFSoC consumption."}


def evaluate_case(pa, rectifier, trajectory, waveform, model, backoff_db, channel_gain, arch=None):
    pair, meta = trajectory.command(waveform, backoff_db)
    if arch is not None:
        independent, folded, _ = ARCHITECTURES[arch]
        coefficients = ssmf.independent_model(model) if independent else model
        raw = ssmf.evaluate(*pair, coefficients, folded=folded, independent=independent)
        pair, adapt_stats = trajectory.adapt(raw)
        meta.update(adapt_stats)
    metrics, wave = chain(pa, rectifier, *pair, channel_gain)
    metrics.update(signal_metrics(waveform, wave["tx_sqrt_w"]))
    metrics.update(meta)
    return metrics, wave


def make_plot(result, waves, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    plot_cases = {"basic_ofdm": result["cases"]["basic_ofdm"],
                  "basic_same_dc": result["controls"]["basic_same_pa_dc"],
                  **{a: result["cases"][a] for a in ARCHITECTURES}}
    names = list(plot_cases)
    xx = np.arange(len(names))
    for i, (key, label) in enumerate((("eta_pa", "PA"), ("eta_rectifier", "EH"), ("eta_pa_times_eh", "PA x EH"))):
        axes[0, 0].bar(xx+(i-1)*.24, [100*plot_cases[n][key] for n in names], .24, label=label)
    axes[0, 0].set_xticks(xx, ["Basic\n8 dB", "Basic\nsame DC", "A", "B", "C / SSMF", "D"])
    axes[0, 0].set(ylabel="Efficiency (%)", title="Same fitted function across A/B/C/D")
    axes[0, 0].legend()
    scan = result["backoff_scan"]
    axes[0, 1].plot([r["command_backoff_db"] for r in scan], [r["waveform_evm_percent"] for r in scan], label="DPD validation EVM")
    bypass_scan = result["basic_backoff_scan"]
    axes[0, 1].plot([r["command_backoff_db"] for r in bypass_scan], [r["waveform_evm_percent"] for r in bypass_scan], label="Basic validation EVM")
    axes[0, 1].axhline(result["selection"]["evm_limit_percent"], linestyle="--", color="gray", label="Basic OFDM limit")
    axes[0, 1].axvline(result["selection"]["backoff_db"], color="#087e8b", label="Selected backoff")
    axes[0, 1].set(xlabel="Virtual command backoff (dB)", ylabel="Waveform EVM (%)", title="Validation-based operating-point selection")
    axes[0, 1].legend(fontsize=8)
    for name, label in (("basic_ofdm", "Basic"), ("C", "C / SSMF")):
        psd = np.mean(abs(np.fft.fft(waves[name]["tx_sqrt_w"].reshape(-1, FFT_SIZE), axis=1))**2, axis=0)
        axes[1, 0].plot(np.fft.fftshift(np.fft.fftfreq(FFT_SIZE))*1e3,
                        10*np.log10(np.maximum(np.fft.fftshift(psd)/psd.sum(), 1e-15)), label=label)
    axes[1, 0].set(xlabel="Baseband frequency (kHz)", ylabel="Power per bin / total (dB)", title="Output spectrum at 1 MS/s")
    axes[1, 0].legend()
    hw = result["hardware_reference"]["architectures"]
    axes[1, 1].bar(list(hw), [r["dynamic_w"] for r in hw.values()], label="DPD core dynamic")
    axes[1, 1].bar(list(hw), [r["device_static_w"] for r in hw.values()], bottom=[r["dynamic_w"] for r in hw.values()], label="Device static")
    axes[1, 1].set(ylabel="Power (W)", title="OLD OOC estimate: 737.28 MS/s, not whole RFSoC")
    axes[1, 1].legend(fontsize=8)
    for ax in axes.flat:
        ax.grid(alpha=.2)
    fig.suptitle("OPA + rectifier comparison / floating simulation and separate hardware evidence", fontsize=13)
    fig.savefig(output, dpi=160)
    plt.close(fig)


def run(output=None, symbols=16, baseline_backoff_db=8., distance_m=1., pa_dc_budget_w=21.324, board_power_file=None):
    if symbols < 1 or not 0 < baseline_backoff_db <= 20 or distance_m <= 0 or pa_dc_budget_w <= 0:
        raise ValueError("Invalid comparison parameters")
    output = Path(output or BUILD / "comparison").resolve()
    output.mkdir(parents=True, exist_ok=True)
    pa, rectifier = ADSAnglePAModel(DEFAULT_DATASET), NonlinearRectifierModel()
    trajectory = OPATrajectory(pa)
    channel_gain = (299792458./pa.carrier_hz/(4*np.pi*distance_m))**2
    model, training = fit_dpd(trajectory)
    validation = ofdm(symbols, 20261021)
    test_waveform = ofdm(symbols, 20261022)
    baseline_val, _ = evaluate_case(pa, rectifier, trajectory, validation, model, baseline_backoff_db, channel_gain)
    scan, bypass_scan = [], []
    for backoff in np.round(np.arange(baseline_backoff_db, -.001, -.1), 8):
        metrics, _ = evaluate_case(pa, rectifier, trajectory, validation, model, backoff, channel_gain, "B")
        metrics["feasible"] = bool(metrics["waveform_evm_percent"] <= baseline_val["waveform_evm_percent"] and
                                    metrics["acpr_worst_dbc"] <= baseline_val["acpr_worst_dbc"] and
                                    metrics["pa_dc_w"] <= pa_dc_budget_w)
        scan.append(metrics)
        bypass_metrics, _ = evaluate_case(pa, rectifier, trajectory, validation, model, backoff, channel_gain)
        bypass_scan.append(bypass_metrics)
    feasible = [r for r in scan if r["feasible"]]
    if not feasible:
        raise ValueError("No DPD backoff meets the baseline EVM/ACPR and PA-DC limit; inspect the model/constraints")
    # Closest to saturation among feasible grid points, following paper Alg. 1.
    chosen = min(feasible, key=lambda r: r["command_backoff_db"])
    selected_backoff = chosen["command_backoff_db"]
    cases, waves = {}, {}
    cases["basic_ofdm"], waves["basic_ofdm"] = evaluate_case(pa, rectifier, trajectory, test_waveform, model, baseline_backoff_db, channel_gain)
    if cases["basic_ofdm"]["pa_dc_w"] > pa_dc_budget_w:
        raise ValueError("Baseline exceeds the specified PA DC budget")
    for arch in ARCHITECTURES:
        cases[arch], waves[arch] = evaluate_case(pa, rectifier, trajectory, test_waveform, model, selected_backoff, channel_gain, arch)
        cases[arch]["held_out_within_validation_limits"] = bool(
            cases[arch]["waveform_evm_percent"] <= baseline_val["waveform_evm_percent"] and
            cases[arch]["acpr_worst_dbc"] <= baseline_val["acpr_worst_dbc"] and
            cases[arch]["pa_dc_w"] <= pa_dc_budget_w)
    max_error = max(float(np.max(abs(waves[a]["tx_sqrt_w"]-waves["C"]["tx_sqrt_w"]))) for a in ARCHITECTURES)
    for a in ARCHITECTURES:
        np.testing.assert_allclose(waves[a]["tx_sqrt_w"], waves["C"]["tx_sqrt_w"], atol=1e-10, rtol=1e-10)
    # An unadjusted backoff can exaggerate apparent DPD benefits. Also evaluate
    # bypass at the same command backoff and at exactly the same average PA DC.
    # This one-dimensional power matching on the evaluation record changes no
    # coefficients and is not used to select the DPD operating point.
    from scipy.optimize import brentq
    def power_difference(backoff):
        r, _ = evaluate_case(pa, rectifier, trajectory, test_waveform, model, backoff, channel_gain)
        return r["pa_dc_w"]-cases["C"]["pa_dc_w"]
    matched_backoff = brentq(power_difference, 0., 30., xtol=1e-10)
    same_dc, _ = evaluate_case(pa, rectifier, trajectory, test_waveform, model, matched_backoff, channel_gain)
    same_backoff, _ = evaluate_case(pa, rectifier, trajectory, test_waveform, model, selected_backoff, channel_gain)
    controls = {"basic_same_pa_dc": same_dc, "basic_same_command_backoff": same_backoff,
                "matching_rule": "Match bypass mean PA DC to DPD on the evaluation waveform by backoff only; do not alter fitted coefficients.",
                "dpd_pa_times_eh_gain_percentage_points_at_same_pa_dc": 100*(cases["C"]["eta_pa_times_eh"]-same_dc["eta_pa_times_eh"]),
                "dpd_rx_dc_relative_gain_at_same_pa_dc": cases["C"]["rx_dc_w"]/same_dc["rx_dc_w"]-1}
    hardware = hardware_evidence()
    board = json.loads(Path(board_power_file).read_text(encoding="utf-8-sig")) if board_power_file else {}
    power_rows = {**cases, "basic_same_pa_dc": same_dc, "basic_same_command_backoff": same_backoff}
    for name, metrics in power_rows.items():
        measured = board.get(name)
        if measured is not None and (not np.isfinite(measured) or measured <= 0):
            raise ValueError("Whole RFSoC/board supply power must be positive watts or null")
        metrics["rfsoc_board_power_w"] = measured
        metrics["eta_with_rfsoc_board"] = metrics["rx_dc_w"]/(metrics["pa_dc_w"]+measured) if measured is not None else None
        metrics["pa_times_eh_with_rfsoc_board"] = metrics["eta_pa_times_eh"]*metrics["pa_dc_w"]/(metrics["pa_dc_w"]+measured) if measured is not None else None
    minimum_demo = {}
    u1, u2 = commands(4096)
    for name, pair in (("bypass", (u1, u2)), ("ssmf", ssmf.phase_only_adapter(*ssmf.evaluate(u1, u2, ssmf.default_model())))):
        minimum_demo[name], _ = chain(pa, rectifier, *pair, channel_gain)
    result = {
        "description": "Paper-inspired backoff selection, ADS phase-trajectory OPA, LS-trained equivalent R4 A/B/C/D. Not the paper's SSPA reproduction or a hardware measurement.",
        "configuration": {"symbols": symbols, "carriers": N_CARRIERS, "oversampling": OVERSAMPLING,
            "sample_rate_hz": 1e6, "distance_m": distance_m, "carrier_hz": pa.carrier_hz,
            "channel_power_gain": channel_gain, "baseline_command_backoff_db": baseline_backoff_db,
            "pa_dc_budget_w": pa_dc_budget_w, "eh_fraction": 1.,
            "mapping": "Digital r=sin(theta), theta in [0,75] deg. RF source amplitude fixed at ADS setting. This is a demo mapping, not a verified physical SCS calibration.",
            "pa_floor_w": float(trajectory.power[0]), "pa_peak_w": float(trajectory.power[-1]),
            "rectifier": "Existing static 915-MHz CW-curve surrogate evaluated at the received envelope; no 3.5-GHz circuit retuning or rectifier memory.",
            "spectrum_constraint": "Validation ACPR no worse than Basic OFDM; no external regulatory mask supplied; all modeled RF power enters EH."},
        "dataset": pa.audit, "training": training,
        "selection": {"backoff_db": selected_backoff, "reduction_db": baseline_backoff_db-selected_backoff,
            "evm_limit_percent": baseline_val["waveform_evm_percent"], "acpr_limit_dbc": baseline_val["acpr_worst_dbc"],
            "rule": "Minimize virtual command backoff on 0.1-dB grid subject to validation EVM<=Basic, ACPR<=Basic, PA DC<=budget; no test-data fitting.",
            "validation_seed": 20261021, "test_seed": 20261022},
        "cases": cases, "backoff_scan": scan, "basic_backoff_scan": bypass_scan,
        "controls": controls, "minimum_demo_same_distance": minimum_demo,
        "hardware_reference": hardware, "architecture_max_tx_error_sqrt_w": max_error,
        "paper_table_I_reference": {"basic_ofdm": [19.9, 43.4, 8.6], "dpd": [26.7, 42.9, 11.4],
            "mu_law": [23.3, 45.9, 10.7], "dpd_mu_law": [31.8, 45.5, 14.5]},
        "paper_table_units": "percent: PA, EH, PA*EH. EH at Rx 0 dBm, product at Tx 30 dBm. Excludes propagation and RFSoC. Quoted, not simulated here.",
    }
    sources = [Path(__file__).resolve(), *(HERE / name for name in
               ("ssmf.py", "run_demo.py", "ads_dataset_reader.py", "opa_angle_model.py", "rectifier_model.py"))]
    result["source_sha256"] = {p.relative_to(REPO).as_posix(): digest(p) for p in sources}
    if board_power_file:
        result["board_power_source"] = {"path": str(Path(board_power_file).resolve()), "sha256": digest(board_power_file),
                                        "scope": "User-supplied whole RFSoC/board supply, counted once; provenance must be established externally."}
    (output/"comparison.json").write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    columns = ["case", "eta_pa", "eta_rectifier", "eta_pa_times_eh", "eta_dc_to_dc", "pa_dc_w", "tx_rf_w", "rx_rf_w", "rx_dc_w",
               "waveform_evm_percent", "acpr_worst_dbc", "command_backoff_db", "rfsoc_board_power_w", "eta_with_rfsoc_board"]
    with (output/"efficiency.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, columns, extrasaction="ignore")
        writer.writeheader()
        for name, row in cases.items():
            writer.writerow({"case": name, **row})
        writer.writerow({"case": "basic_same_pa_dc", **same_dc})
        writer.writerow({"case": "basic_same_command_backoff", **same_backoff})
    np.savez_compressed(output/"waveforms_and_coefficients.npz", ofdm=test_waveform, main=model["main"], cross=model["cross"], slots=model["slots"],
                        **{f"{name}_{key}": value for name, wave in waves.items() for key, value in wave.items()})
    make_plot(result, waves, output/"comparison.png")
    from write_comparison_report import write_report
    write_report(result, output)
    print("Case        PA (%)    EH (%)   PA*EH (%)   DC/DC (%)   PA DC(W)  Rx DC(uW)   EVM (%)   ACPR(dBc)")
    for name, r in cases.items():
        print(f"{name:10s} {100*r['eta_pa']:8.4f} {100*r['eta_rectifier']:9.4f} {100*r['eta_pa_times_eh']:11.4f} "
              f"{100*r['eta_dc_to_dc']:11.7f} {r['pa_dc_w']:10.4f} {1e6*r['rx_dc_w']:10.4f} {r['waveform_evm_percent']:9.4f} {r['acpr_worst_dbc']:11.4f}")
    print(f"Selected command backoff: {selected_backoff:.1f} dB; A/B/C/D max error: {max_error:.3e} sqrt(W)")
    print(f"Held-out limits: {[cases[a]['held_out_within_validation_limits'] for a in ARCHITECTURES]}")
    print(f"Power-matched Basic: backoff={matched_backoff:.4f} dB, PA={100*same_dc['eta_pa']:.4f}%, EH={100*same_dc['eta_rectifier']:.4f}%, "
          f"PA*EH={100*same_dc['eta_pa_times_eh']:.4f}%, Rx DC={1e6*same_dc['rx_dc_w']:.4f} uW")
    print(f"DPD gain at the same PA DC: {controls['dpd_pa_times_eh_gain_percentage_points_at_same_pa_dc']:.4f} percentage points")
    print(f"Results: {output}")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--symbols", type=int, default=16)
    parser.add_argument("--baseline-backoff-db", type=float, default=8.)
    parser.add_argument("--distance-m", type=float, default=1.)
    parser.add_argument("--pa-dc-budget-w", type=float, default=21.324)
    parser.add_argument("--board-power-file", type=Path)
    args = parser.parse_args()
    run(args.output, args.symbols, args.baseline_backoff_db, args.distance_m, args.pa_dc_budget_w, args.board_power_file)
