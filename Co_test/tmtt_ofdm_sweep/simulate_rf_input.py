"""Compare four frozen drive methods at equal mean RF input to the two PA ports.

Only the level of the baseband command changes. Both PA input calibration and
the generated drive pair are untouched. Output powers are evaluated freely.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from simulate_sweep import (COUNTS, HERE, MEANS, METHODS, PEAKS, PROJECT, DriveLaw,
                            Inverse, OPA, SSMFModel, derive, export_csv, np)
from scipy.optimize import brentq


MATCH_DB = 1e-4


def brackets(path, seeds):
    """Read the independently observed port-input range of each method and record."""
    grids = {(s, m): [] for s in seeds for m in METHODS}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            k = (int(row["seed"]), row["method"])
            if k not in grids:
                raise ValueError(f"Unexpected seed/method in BB sweep: {k}")
            if int(row["unsafe_samples"]) or int(row["overdrive_samples"]):
                raise ValueError(f"Invalid BB sweep range for {k}")
            grids[k].append((float(row["bb_input_dbfs"]), float(row["pin_dbm"])))
    for key, pairs in grids.items():
        values = np.array(sorted(pairs))
        if (len(pairs)<2 or not np.isfinite(values).all()
                or np.any(np.diff(values, axis=0)<=0)):
            raise ValueError(f"Expected distinct ascending BB and RF levels for {key}")
        grids[key] = values
    lower = max(a[0, 1] for a in grids.values())
    upper = min(a[-1, 1] for a in grids.values())
    return grids, lower, upper


def match_level(target, grid, drive, pref, wref):
    """Bracket using recorded port powers, then solve on the full command record."""
    hi = int(np.clip(np.searchsorted(grid[:, 1], target), 1, len(grid)-1))
    left, right = grid[hi-1, 0], grid[hi, 0]
    tested = {}

    def error(level):
        if level not in tested:
            w1, w2, _ = drive(level)
            power = pref[0]*np.mean(abs(w1)**2)/wref**2 + pref[1]*np.mean(abs(w2)**2)/wref**2
            tested[level] = float(10*np.log10(1000*power) - target)
        return tested[level]

    el, er = error(left), error(right)
    if min(abs(el), abs(er)) > MATCH_DB or el*er <= 0:
        if el*er > 0:
            raise ValueError(f"Frozen drives no longer bracket {target} dBm")
        brentq(error, left, right, xtol=2e-10)
    # For a quantized drive the closest observed side of a step can be better
    # than the solver's last iterate. Never scale the resulting RF drive pair.
    chosen = min(tested, key=lambda level:abs(tested[level]))
    if abs(tested[chosen]) > MATCH_DB:
        raise ValueError(f"Cannot match {target:g} dBm within {MATCH_DB} dB: {tested[chosen]:g}")
    return chosen


def run_record(job):
    source, config, seed, grids, targets = job
    with np.load(source/f"waveforms_{seed}.npz", allow_pickle=False) as saved:
        waveform = saved["x"]
    unit = waveform/np.sqrt(np.mean(abs(waveform)**2))
    peak = config["peak_target_w"]
    rf = OPA()
    load = np.linspace(0., 1., 161)
    outputs = {}
    for method, name in zip(METHODS[:2], ("balanced", "min_supply")):
        law = DriveLaw(**config["selected_laws"][name])
        inv = Inverse(law, rf.forward(*law.drives(load)), load, peak)
        outputs[method] = lambda x, inv=inv:(*inv.drives(x), {})
    for method, name in zip(METHODS[2:], ("balanced_R4", "R4")):
        model = SSMFModel.load(source/(name+".npz"))
        if model.structure != "R4" or model.coefficient_count != 36:
            raise ValueError("Expected frozen 36-coefficient R4")
        outputs[method] = lambda x, model=model:model.predict_fixed(x, bits=18, frac=14, folded=True)

    rows = []
    for method in METHODS:
        def drive(level):
            return outputs[method](unit*10**(level/20.))

        for target in targets:
            level = match_level(target, grids[method], drive, rf.model.p_in_ref_w, rf.model.w_ref)
            x = unit*10**(level/20.)
            w1,w2,stats = outputs[method](x)
            response = rf.forward(w1, w2)
            mean_bb = float(np.mean(abs(x)**2))
            peak_bb = float(np.max(abs(x)))
            if peak_bb>1+1e-12 or abs(10*np.log10(mean_bb)-level)>1e-9:
                raise ArithmeticError("BB target must remain inside the calibrated unit disk")
            row = dict(rf_input_dbm=target, bb_input_dbfs=level, method=method, seed=seed,
                       n_samples=len(x), bb_mean_fs2=mean_bb, bb_peak_fs=peak_bb,
                       target_pout_w=peak*mean_bb,
                       output_error_power_w=float(np.mean(abs(response["y"]-np.sqrt(peak)*x)**2)))
            for field, key in (("pout_w","p_out_w"), ("pin_w","p_in_w"), ("pdc_w","p_dc_w"),
                               ("pin1_w","pin1_w"), ("pin2_w","pin2_w")):
                row[field] = float(np.mean(response[key]))
            row.update(peak_pin1_w=float(np.max(response["pin1_w"])),
                       peak_pin2_w=float(np.max(response["pin2_w"])),
                       peak_pout_w=float(np.max(response["p_out_w"])),
                       min_vds_v=float(np.min(response["vds_min_v"])),
                       max_residual_a=float(np.max(response["residual_a"])),
                       unsafe_samples=int(np.sum(~response["safe"])),
                       overdrive_samples=int(np.sum(np.maximum(response["pin1_w"],
                                               response["pin2_w"])>1+1e-10)),
                       fixed_saturation_events=sum(stats.get(k,0) for k in (
                           "input_saturation", "coefficient_clipped_components", "feature_saturation",
                           "output_saturation", "horner_saturation", "accumulator_overflow")))
            derive(row)
            row["match_error_db"] = row["pin_dbm"] - target
            if (any(row[k] for k in COUNTS) or abs(row["match_error_db"])>MATCH_DB
                    or abs(row["pin_w"]-row["pin1_w"]-row["pin2_w"])>1e-12):
                raise ArithmeticError(f"Port-input, saturation or operating-point check failed: {row}")
            rows.append(row)
    return rows


def pool_rf(rows, targets, seeds):
    result = []
    for target in targets:
        for method in METHODS:
            group = [r for r in rows if r["rf_input_dbm"]==target and r["method"]==method]
            if sorted(r["seed"] for r in group) != sorted(seeds):
                raise ValueError("missing or duplicated seed in RF input sweep")
            n = sum(r["n_samples"] for r in group)
            pooled = dict(rf_input_dbm=target, method=method, n_records=len(group), n_samples=n)
            for key in MEANS:
                pooled[key] = sum(r[key]*r["n_samples"] for r in group)/n
            pooled.update({key:max(r[key] for r in group) for key in PEAKS})
            pooled["min_vds_v"] = min(r["min_vds_v"] for r in group)
            pooled.update({key:sum(r[key] for r in group) for key in COUNTS})
            # Average baseband command power first, then convert to dBFS.
            pooled["bb_input_dbfs"] = float(10*np.log10(pooled["bb_mean_fs2"]))
            pooled["bb_input_dbfs_min"] = min(r["bb_input_dbfs"] for r in group)
            pooled["bb_input_dbfs_max"] = max(r["bb_input_dbfs"] for r in group)
            derive(pooled)
            pooled["match_error_db"] = pooled["pin_dbm"]-target
            result.append(pooled)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=PROJECT/"results", help="frozen model and OFDM files")
    parser.add_argument("--bb-records", type=Path, default=HERE/"by_record.csv",
                        help="per-record sweep from simulate_sweep.py")
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--rf-levels", type=float, nargs="+",
                        help="target total RF input levels in dBm; default is a 1 dB grid in the intersection")
    args = parser.parse_args()
    source = args.source.resolve()
    config = json.loads((source/"run_manifest.json").read_text(encoding="utf-8"))
    seeds = config["test_seeds"]
    grids, lo, hi = brackets(args.bb_records, seeds)
    levels = ([float(i) for i in range(math.ceil(lo), math.floor(hi)+1)] if args.rf_levels is None
              else sorted(set(args.rf_levels)))
    if (len(levels)<2 or not np.isfinite(levels).all() or min(levels)<lo or max(levels)>hi or args.jobs<1):
        parser.error(f"require two or more levels in [{lo:.8g}, {hi:.8g}] dBm and at least one worker")
    jobs = [(source, config, s, {m:grids[s,m] for m in METHODS}, levels) for s in seeds]
    if args.jobs==1:
        groups = list(map(run_record, jobs))
    else:
        with ProcessPoolExecutor(max_workers=min(len(seeds),args.jobs)) as workers:
            groups = list(workers.map(run_record, jobs))
    rows = sorted((r for group in groups for r in group),
                  key=lambda r:(r["rf_input_dbm"], r["seed"], METHODS.index(r["method"])))
    pooled = pool_rf(rows, levels, seeds)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    from plot_sweep import draw
    with TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        export_csv(stage/"rf_input_by_record.csv", rows)
        export_csv(stage/"rf_input_plot_data.csv", pooled)
        draw(stage/"rf_input_plot_data.csv", stage, rf_input=True)
        for p in stage.iterdir():
            p.replace(out/p.name)
    worst = max(abs(r["match_error_db"]) for r in rows)
    print(f"RF range [{lo:.5f}, {hi:.5f}] dBm; {len(rows)} matched records, {len(pooled)} plotted points; "
          f"max input error = {worst:.8g} dB")


if __name__ == "__main__":
    main()
