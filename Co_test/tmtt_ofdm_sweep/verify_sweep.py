"""Verify the common OFDM input, measured OPA powers and pooled efficiencies."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CO_TEST = HERE.parent
sys.path.insert(0, str(CO_TEST))

from rf_model import OPA
from sources.ssmf_core import fixed_model
from ssmf_operator import SSMFModel
from trajectory import DriveLaw, Inverse


METHODS = ("balanced_direct", "mixed_direct", "balanced_r4", "mixed_r4")
SEEDS = (8101, 8102, 8103)
MEAN_POWERS = ("pout_w", "pin1_w", "pin2_w", "pin_w", "pdc_w")
AVERAGES = (*MEAN_POWERS, "bb_mean_fs2", "target_pout_w", "output_error_power_w")
MAXIMA = ("bb_peak_fs", "peak_pin1_w", "peak_pin2_w", "peak_pout_w", "max_residual_a")
COUNTERS = ("unsafe_samples", "overdrive_samples", "fixed_saturation_events")


def require(condition, label):
    if not condition:
        raise ValueError(label)


def near(actual, expected, label, *, atol=2e-11, rtol=1e-8):
    actual, expected = np.asarray(actual), np.asarray(expected)
    if actual.shape != expected.shape or not np.allclose(actual, expected, atol=atol, rtol=rtol):
        raise ValueError(f"{label}: calculated and recorded values differ")


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        data = list(csv.DictReader(stream))
    require(data, f"No data rows in {path}")
    return data


def original_fixed(model, x):
    """Work3 Q18.14 RTL oracle, with command phasors derived independently."""
    phi = np.angle(x)
    theta = np.arccos(np.minimum(1.0, np.abs(x)))
    command = .5*np.exp(1j*np.column_stack((phi+theta, phi-theta)))
    words = np.rint(np.stack((command.real, command.imag), axis=-1)*32768).astype(np.int64)
    a, b = fixed_model(model.rtl_coefficients(), words[:, 0], words[:, 1])
    return (a[:, 0]+1j*a[:, 1])/32768, (b[:, 0]+1j*b[:, 1])/32768


def scalar_points(radio, w1, w2, indices):
    """Recover the complex output from the original public scalar opa() phasor."""
    rows = []
    for i in indices:
        a, b = w1[i], w2[i]
        pin1, pin2 = 2*np.abs([a, b])**2
        delta = np.angle(a*b.conjugate()) if a and b else 0.0
        rotation = np.angle(a)-delta/2 if a else np.angle(b)+delta/2
        pout, de, pae, details = radio.reference(pin1, pin2, np.rad2deg(delta))
        y = details["vo"]*np.sqrt(radio.model.YL/2)*np.exp(1j*rotation)
        rows.append((y, pout, details["P_DC_W"], de, pae))
    return tuple(np.asarray(column) for column in zip(*rows))


def source_record(folder, seed):
    with np.load(folder/f"waveforms_{seed}.npz", allow_pickle=False) as archive:
        x = archive["x"]
    require(x.shape == (4096,) and np.all(np.isfinite(x)), f"Invalid source waveform {seed}")
    return x/np.sqrt(np.mean(abs(x)**2))


def check_power_accounting(row, label):
    vals = {key:float(row[key]) for key in (*MEAN_POWERS, "pae_pct", "de_pct")}
    require(all(np.isfinite(list(vals.values()))), f"Nonfinite RF metric {label}")
    require(all(vals[key] >= 0 for key in MEAN_POWERS) and vals["pdc_w"] > 0,
            f"Negative power or zero PA supply {label}")
    near(vals["pin_w"], vals["pin1_w"]+vals["pin2_w"], f"RF input power sum {label}")
    near(vals["de_pct"], 100*vals["pout_w"]/vals["pdc_w"], f"DE power ratio {label}")
    near(vals["pae_pct"], 100*(vals["pout_w"]-vals["pin_w"])/vals["pdc_w"], f"PAE power ratio {label}")
    for field, power in (("pin_dbm", vals["pin_w"]), ("pout_dbm", vals["pout_w"])):
        near(float(row[field]), 10*np.log10(1000*power), f"{field} in dBm {label}")
    near(float(row["output_nmse_db"]),
         10*np.log10(float(row["output_error_power_w"])/float(row["target_pout_w"])), f"NMSE {label}")
    require(vals["pout_w"] <= vals["pdc_w"] + 1e-9, f"Power balance {label}")


def replay_record(row, x, reference, models, radio, full_scale_w):
    method, seed = row["method"], int(row["seed"])
    family, implementation = method.split("_")
    if implementation == "r4":
        a, b = original_fixed(models[family], x)
    else:
        a, b = reference[family].drives(x)
    # No free gain or phase alignment. The original OPA bridge receives these drives.
    rf = radio.forward(a, b)
    pa_dc = np.mean(rf["p_dc_w"])
    pout = np.mean(np.abs(rf["y"])**2)
    pin1, pin2 = 2*np.abs(a)**2, 2*np.abs(b)**2
    pin = np.mean(pin1+pin2)
    expected = {"pin1_w":np.mean(pin1), "pin2_w":np.mean(pin2), "pin_w":pin,
                "pdc_w":pa_dc, "pout_w":pout, "de_pct":100*pout/pa_dc,
                "pae_pct":100*(pout-pin)/pa_dc, "min_vds_v":np.min(rf["vds_min_v"]),
                "peak_pin1_w":np.max(pin1), "peak_pin2_w":np.max(pin2),
                "peak_pout_w":np.max(abs(rf["y"])**2), "max_residual_a":np.max(rf["residual_a"]),
                "output_error_power_w":np.mean(abs(rf["y"]-np.sqrt(full_scale_w)*x)**2),
                "unsafe_samples":np.count_nonzero(~rf["safe"]),
                "overdrive_samples":np.count_nonzero(np.maximum(pin1, pin2) > 1+1e-10)}
    label = f"{method}/{row['bb_input_dbfs']}/{seed}"
    for field, value in expected.items():
        near(value, float(row[field]), f"OPA replay {label}/{field}")
    indices = np.unique([0, len(x)//2, int(np.argmax(abs(x)))])
    y, power, dc, de, pae = scalar_points(radio, a, b, indices)
    for key, result in (("y", y), ("p_out_w", power), ("p_dc_w", dc), ("de_pct", de), ("pae_pct", pae)):
        near(result, rf[key][indices], f"Original scalar opa() {label}/{key}", atol=3e-8)
    return len(indices)


def verify_axis(records, aggregate, axis, waves, radio, ref, models, full_scale_w, replay_all, expected_levels=None):
    record = {(float(r[axis]), r["method"], int(r["seed"])):r for r in records}
    pooled = {(float(r[axis]), r["method"]):r for r in aggregate}
    levels = sorted(set(k[0] for k in record))
    require(len(levels) >= 2 and np.isfinite(levels).all(), "Missing OFDM input-level sweep")
    if expected_levels is not None:
        near(levels, sorted(expected_levels), f"Manifest {axis} levels")
    groups = {(level, method) for level in levels for method in METHODS}
    cases = {(level, method, seed) for level, method in groups for seed in SEEDS}
    require(len(records) == len(record) and set(record) == cases, "Record keys incomplete or duplicated")
    require(len(aggregate) == len(pooled) and set(pooled) == groups, "Pooled keys incomplete or duplicated")
    replay_levels = set(levels if replay_all else (levels[0], levels[len(levels)//2], levels[-1]))
    replayed = scalar_count = 0
    for (level, method, seed), row in record.items():
        label = f"{level}/{method}/{seed}"
        x = waves[seed]*10**(float(row["bb_input_dbfs"])/20)
        require(int(row["n_samples"]) == len(x), f"Record length {label}")
        require(np.max(abs(x)) <= 1+1e-12, f"Command beyond unit disk {label}")
        near(float(row["bb_mean_fs2"]), np.mean(abs(x)**2), f"Measured common input power {label}")
        near(float(row["bb_peak_fs"]), np.max(abs(x)), f"Common input peak {label}")
        near(float(row["target_pout_w"]), full_scale_w*np.mean(abs(x)**2), f"Ideal output {label}")
        check_power_accounting(row, label)
        if axis == "rf_input_dbm":
            error_db = 10*np.log10(1000*float(row["pin_w"]))-level
            near(float(row["match_error_db"]), error_db, f"RF input mismatch column {label}")
            require(abs(error_db) <= 1.00001e-4, f"RF input matching exceeds tolerance {label}")
        require(int(row["unsafe_samples"]) == int(row["overdrive_samples"]) == 0,
                f"Unsafe OPA samples {label}")
        require(float(row["min_vds_v"]) >= -1e-9 and
                all(0 <= float(row[k]) <= 1+1e-10 for k in ("peak_pin1_w", "peak_pin2_w")),
                f"OPA operating range {label}")
        if level in replay_levels:
            scalar_count += replay_record(row, x, ref, models, radio, full_scale_w)
            replayed += 1
    for (level, method), summary in pooled.items():
        rows = [record[(level, method, seed)] for seed in SEEDS]
        weights = np.array([int(r["n_samples"]) for r in rows])
        require(int(summary["n_records"]) == len(rows), "Aggregate seed count")
        require(int(summary["n_samples"]) == sum(weights), "Aggregate sample count")
        for k in AVERAGES:
            value = np.average([float(r[k]) for r in rows], weights=weights)
            near(float(summary[k]), value, f"Pooled mean {level}/{method}/{k}")
        for k, reducer in [(k,max) for k in MAXIMA]+[(k,sum) for k in COUNTERS]+[("min_vds_v",min)]:
            near(float(summary[k]), reducer(float(r[k]) for r in rows), f"Pooled extremum/count {k}")
        check_power_accounting(summary, f"{axis}/{level}/{method}")
        dc_sum = np.dot(weights, [float(r["pdc_w"]) for r in rows])
        out_sum = np.dot(weights, [float(r["pout_w"]) for r in rows])
        in_sum = np.dot(weights, [float(r["pin_w"]) for r in rows])
        near(float(summary["de_pct"]), 100*out_sum/dc_sum, "Pooled DE")
        near(float(summary["pae_pct"]), 100*(out_sum-in_sum)/dc_sum, "Pooled PAE")
        if axis == "rf_input_dbm":
            near(float(summary["bb_input_dbfs"]), 10*np.log10(float(summary["bb_mean_fs2"])), "Pooled BB level")
            actual_levels = [float(r["bb_input_dbfs"]) for r in rows]
            near(float(summary["bb_input_dbfs_min"]), min(actual_levels), "Minimum BB level")
            near(float(summary["bb_input_dbfs_max"]), max(actual_levels), "Maximum BB level")
            near(float(summary["match_error_db"]), float(summary["pin_dbm"])-level, "Pooled RF input error")
    print(f"{axis}: verified {len(records)} record rows and {len(aggregate)} plot rows at {len(levels)} "
          f"input levels. Replayed {replayed} full records and {scalar_count} original scalar OPA points.")


def verify(out, source, replay_all=False):
    manifest = json.loads((source/"run_manifest.json").read_text(encoding="utf-8"))
    sweep = json.loads((out/"sweep_manifest.json").read_text(encoding="utf-8"))
    require(tuple(manifest["test_seeds"]) == tuple(sweep["seeds"]) == SEEDS, "Source seed list changed")
    require(set(sweep["methods"]) == set(METHODS), "Source methods changed")
    for file, expected in sweep["source_files_sha256"].items():
        require(hashlib.sha256((source/file).read_bytes()).hexdigest() == expected, f"Source file changed: {file}")
    waves = {seed:source_record(source, seed) for seed in SEEDS}
    radio = OPA()
    models = {name:SSMFModel.load(source/file) for name, file in (("balanced","balanced_R4.npz"),
                                                                   ("mixed","R4.npz"))}
    load = np.linspace(0., 1., 161)
    ref = {}
    peak = float(manifest["peak_target_w"])
    for family, case in (("balanced","balanced"), ("mixed","min_supply")):
        require(sweep["selected_laws"][case] == manifest["selected_laws"][case], "Reference law changed")
        law = DriveLaw(**manifest["selected_laws"][case])
        response = radio.forward(*law.drives(load))
        ref[family] = Inverse(law, response, load, peak)
    verify_axis(read_table(out/"by_record.csv"), read_table(out/"plot_data.csv"), "bb_input_dbfs",
                waves, radio, ref, models, peak, replay_all, sweep["input_levels_dbfs"])
    rf_record, rf_plot = out/"rf_input_by_record.csv", out/"rf_input_plot_data.csv"
    if rf_record.is_file() or rf_plot.is_file():
        require(rf_record.is_file() and rf_plot.is_file(), "Only one of the two RF-port sweep tables exists")
        verify_axis(read_table(rf_record), read_table(rf_plot), "rf_input_dbm",
                    waves, radio, ref, models, peak, replay_all)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE, help="Directory with sweep CSV files")
    p.add_argument("--source", type=Path, default=CO_TEST/"results", help="Original Co_test run directory")
    p.add_argument("--all", action="store_true", help="Replay all levels in the OPA; default checks low, middle and high")
    args = p.parse_args()
    verify(args.out.resolve(), args.source.resolve(), args.all)
