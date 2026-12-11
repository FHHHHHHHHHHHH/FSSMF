"""Compare frozen reference drives and fixed R4 on identical OFDM input records."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
sys.path.insert(0, str(PROJECT))
from experiment import export_csv
from rf_model import OPA
from ssmf_operator import SSMFModel
from trajectory import DriveLaw, Inverse


METHODS = ("balanced_direct", "mixed_direct", "balanced_r4", "mixed_r4")
DEFAULT_LEVELS = (*np.arange(-30., -9., .5).tolist(), -9.1)
MEANS = ("bb_mean_fs2", "target_pout_w", "pout_w", "pin1_w", "pin2_w", "pin_w",
         "pdc_w", "output_error_power_w")
PEAKS = ("bb_peak_fs", "peak_pin1_w", "peak_pin2_w", "peak_pout_w", "max_residual_a")
COUNTS = ("unsafe_samples", "overdrive_samples", "fixed_saturation_events")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def derive(row):
    out, dc = row["pout_w"], row["pdc_w"]
    row["de_pct"] = 100*out/dc
    row["pae_pct"] = 100*(out-row["pin_w"])/dc
    row["pout_dbm"] = 10*np.log10(1000*out)
    row["pin_dbm"] = 10*np.log10(1000*row["pin_w"])
    row["output_nmse_db"] = 10*np.log10(row["output_error_power_w"]/row["target_pout_w"])
    return row


def run_seed(job):
    source, config, seed, levels = job
    with np.load(source/f"waveforms_{seed}.npz", allow_pickle=False) as saved:
        raw = saved["x"]
    unit_rms = raw/np.sqrt(np.mean(abs(raw)**2))
    peak_w = config["peak_target_w"]
    pa = OPA()
    load = np.linspace(0, 1, 161)
    refs = []
    for name in ("balanced", "min_supply"):
        law = DriveLaw(**config["selected_laws"][name])
        refs.append(Inverse(law, pa.forward(*law.drives(load)), load, peak_w))
    models = [SSMFModel.load(source/(name+".npz")) for name in ("balanced_R4","R4")]
    if any(m.structure != "R4" or m.coefficient_count != 36 for m in models):
        raise ValueError("Both fitted trajectories require the frozen 36-coefficient R4")
    rows = []
    for level in levels:
        x = unit_rms * 10**(level/20)
        mean_in = float(np.mean(abs(x)**2))
        peak_in = float(np.max(abs(x)))
        if peak_in > 1+1e-12:
            raise ValueError(f"seed {seed}, {level:g} dBFS exceeds the unit input disk")
        target = np.sqrt(peak_w)*x
        pairs = [(*ref.drives(x), {}) for ref in refs]
        pairs.extend(model.predict_fixed(x, bits=18, frac=14, folded=True) for model in models)
        for name, (w1,w2,stats) in zip(METHODS,pairs):
            # Every method sees x unchanged. Evaluate the raw drive pair at the PA ports.
            r = pa.forward(w1,w2)
            row = dict(bb_input_dbfs=level, method=name, seed=seed, n_samples=len(raw),
                       bb_mean_fs2=mean_in, bb_peak_fs=peak_in, target_pout_w=peak_w*mean_in,
                       pout_w=float(r["p_out_w"].mean()), pin1_w=float(r["pin1_w"].mean()),
                       pin2_w=float(r["pin2_w"].mean()), pin_w=float(r["p_in_w"].mean()),
                       pdc_w=float(r["p_dc_w"].mean()),
                       output_error_power_w=float(np.mean(abs(r["y"]-target)**2)),
                       min_vds_v=float(r["vds_min_v"].min()), peak_pin1_w=float(r["pin1_w"].max()),
                       peak_pin2_w=float(r["pin2_w"].max()), peak_pout_w=float(r["p_out_w"].max()),
                       max_residual_a=float(r["residual_a"].max()),
                       unsafe_samples=int(np.count_nonzero(~r["safe"])),
                       overdrive_samples=int(np.count_nonzero(np.maximum(r["pin1_w"],r["pin2_w"])>1+1e-10)),
                       fixed_saturation_events=sum(int(stats.get(k,0)) for k in ("input_saturation",
                           "coefficient_clipped_components","feature_saturation","output_saturation",
                           "horner_saturation","accumulator_overflow")))
            if row["unsafe_samples"] or row["overdrive_samples"]:
                raise ValueError(f"seed {seed}, {level:g} dBFS, {name} exceeds the OPA operating domain")
            rows.append(derive(row))
    return rows


def pool(rows, levels):
    pooled = []
    for level in levels:
        for method in METHODS:
            group = [r for r in rows if r["bb_input_dbfs"]==level and r["method"]==method]
            samples = sum(r["n_samples"] for r in group)
            ag = dict(bb_input_dbfs=level,method=method,n_records=len(group),n_samples=samples)
            for key in MEANS:
                ag[key] = sum(r[key]*r["n_samples"] for r in group)/samples
            ag.update({key:max(r[key] for r in group) for key in PEAKS})
            ag["min_vds_v"] = min(r["min_vds_v"] for r in group)
            ag.update({key:sum(r[key] for r in group) for key in COUNTS})
            pooled.append(derive(ag))
    return pooled


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=PROJECT/"results",help="Frozen joint experiment directory")
    parser.add_argument("--out",type=Path,default=HERE)
    parser.add_argument("--jobs",type=int,default=3)
    parser.add_argument("--levels",type=float,nargs="+",default=DEFAULT_LEVELS,help="Average OFDM input levels in dBFS")
    args = parser.parse_args()
    levels = sorted(set(args.levels))
    if len(levels)<2 or not np.all(np.isfinite(levels)) or args.jobs < 1:
        parser.error("supply at least two distinct finite levels and a positive worker count")
    source, out = args.source.resolve(), args.out.resolve()
    config = json.loads((source/"run_manifest.json").read_text(encoding="utf-8"))
    seeds = config["test_seeds"]
    if config["selected_laws"]["min_pa"] != config["selected_laws"]["min_supply"]:
        raise ValueError("This comparison requires the saved mixed R4 training trajectory to match the PA optimum")
    jobs = [(source,config,s,levels) for s in seeds]
    if args.jobs==1:
        blocks = [run_seed(job) for job in jobs]
    else:
        with ProcessPoolExecutor(max_workers=min(args.jobs,len(jobs))) as workers:
            blocks = list(workers.map(run_seed,jobs))
    rows = sorted((r for block in blocks for r in block),
                  key=lambda r:(r["bb_input_dbfs"],r["seed"],METHODS.index(r["method"])))
    averaged = pool(rows,levels)
    inputs = ["run_manifest.json", "R4.npz", "balanced_R4.npz", *[f"waveforms_{s}.npz" for s in seeds]]
    manifest = dict(sample_rate_hz=config["sample_rate_hz"],fft=config["fft"],active_tones=config["active_tones"],
                    peak_target_w=config["peak_target_w"],seeds=seeds,input_levels_dbfs=levels,
                    input_reference="E[abs(x)^2], |x|=1 is full scale",methods=METHODS,
                    aggregation="ratios of sample-summed powers across held-out records",
                    source_files_sha256={f:sha(source/f) for f in inputs},
                    selected_laws={k:config["selected_laws"][k] for k in ("balanced","min_supply")},
                    source_directory=os.path.relpath(source,out),
                    samples_per_record={s:blocks[i][0]["n_samples"] for i,s in enumerate(seeds)})
    out.mkdir(parents=True,exist_ok=True)
    from plot_sweep import draw
    with TemporaryDirectory(dir=out,prefix="render_") as stage:
        stage = Path(stage)
        export_csv(stage/"by_record.csv",rows)
        export_csv(stage/"plot_data.csv",averaged)
        (stage/"sweep_manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
        draw(stage/"plot_data.csv",stage)
        for f in stage.iterdir():
            f.replace(out/f.name)
    print(f"{len(levels)} input powers, {len(rows)} seed/method/level records, {len(averaged)} plotted points in {out}")


if __name__ == "__main__":
    main()
