"""Match OPA reference and frozen R4 methods at equal average RF launch power."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import brentq, lsq_linear

PAPER = Path(__file__).resolve().parents[1]
CORE = PAPER.parent
SOURCE = CORE / "results"
DATA = PAPER / "data"
CACHE_PATH = DATA / "opa_matched_rf.npz"
sys.path.insert(0, str(CORE))

from experiment import ACTIVE, FFT, FS, export_csv, waveform
from rf_model import OPA
from sources.ssmf_core import state
from ssmf_operator import SSMFModel, _design, _layout, commands
from trajectory import DriveLaw, Inverse


METHODS = ("opa_equal_direct", "opa_mixed_direct", "opa_equal_r4", "opa_mixed_r4")
POWERS = (0.4, 0.8, 1.2, 1.6, 2.0, 2.4)
SEEDS = (8101, 8102, 8103)
LABELS = ("Equal-amplitude reference", "Mixed-mode reference",
          "Equal-amplitude R4", "Mixed-mode R4")
CAPTURE_FIELDS = ("y","p_out_w","p_in_w","p_dc_w","pin1_w","pin2_w","idc2_a","safe",
                  "vds_min_v","residual_a")
SATURATION_FIELDS = ("coefficient_clipped_components","input_saturation","feature_saturation",
                     "horner_saturation","accumulator_overflow","output_saturation")
TONES = np.r_[-np.arange(ACTIVE//2,0,-1),np.arange(1,ACTIVE//2+1)]
TOL_W = 3e-6
REFIT_TRAIN = (6211, 6212, 6213, 6214)
REFIT_VALIDATION = (6311, 6312)
REFIT_RIDGES = (1e-9, 1e-7, 1e-5, 1e-3)
REFIT_COMPONENT_LIMIT = 7.75


def fingerprints():
    files=("run_manifest.json","balanced_R4.npz","R4.npz",
           *[f"waveforms_{seed}.npz" for seed in SEEDS])
    return {key:sha256((SOURCE/key).read_bytes()).hexdigest() for key in files}


def unit_rms(x):
    x = np.asarray(x, dtype=np.complex128)
    if x.ndim != 1 or len(x) == 0 or not np.isfinite(x).all() or not np.any(abs(x)>0):
        raise ValueError("Expected a finite nonzero 1-D reference record")
    return x/np.sqrt(np.mean(abs(x)**2))


def profile_key(name, seed, target_w):
    return f"{name}__{seed}__{target_w:.9f}"


def valid(response):
    return (bool(np.all(response["safe"])) and np.min(response["vds_min_v"])>=0
            and max(np.max(response["pin1_w"]),np.max(response["pin2_w"]))<=1+1e-10)


class OPATransmitters:
    """Reuse the existing RF model and frozen paths. Input records are unit-RMS internally."""

    def __init__(self, cache_path=CACHE_PATH):
        self.pa = OPA()
        self.manifest = json.loads((SOURCE/"run_manifest.json").read_text(encoding="utf-8-sig"))
        self.peak_w = self.manifest["peak_target_w"]
        self.models = {"opa_equal_r4":SSMFModel.load(SOURCE/"balanced_R4.npz"),
                       "opa_mixed_r4":SSMFModel.load(SOURCE/"R4.npz")}
        self.references = {}
        load = np.linspace(0.,1.,161)
        for family, law_name in (("opa_equal_direct","balanced"),("opa_mixed_direct","min_supply")):
            law = DriveLaw(**self.manifest["selected_laws"][law_name])
            self.references[family] = Inverse(law,self.pa.forward(*law.drives(load)),load,self.peak_w)
        self.cache_path = Path(cache_path) if cache_path is not None else None
        if self.cache_path is not None and self.cache_path.is_file():
            manifest_path = self.cache_path.with_name("opa_matched_manifest.json")
            if (not manifest_path.is_file()
                or json.loads(manifest_path.read_text(encoding="utf-8"))["source_files"]!=fingerprints()):
                self.cache_path = None

    def _from_cache(self, name, x, target_w, seed):
        if seed is None or self.cache_path is None or not self.cache_path.is_file():
            return None
        prefix = profile_key(name,seed,target_w)
        with np.load(self.cache_path,allow_pickle=False) as archive:
            if f"{prefix}__gain" not in archive:
                return None
            cached_x = archive[f"x__{seed}"]
            if x.shape != cached_x.shape or not np.allclose(x,cached_x,rtol=2e-14,atol=2e-14):
                raise ValueError("Waveform differs from the requested matched-power cache record")
            r = {k:archive[f"{prefix}__{k}"] for k in CAPTURE_FIELDS}
            scale = float(archive[f"{prefix}__gain"])
        if not valid(r) or abs(np.mean(r["p_out_w"])-target_w)>TOL_W:
            raise ArithmeticError("Cached OPA waveform failed launch or safety check")
        return r,scale

    def at_launch(self,name,x,target_w,seed=None):
        """Return (per-sample RF response, launch gain relative to unit-RMS x)."""
        if name not in METHODS or not np.isfinite(target_w) or target_w<=0:
            raise ValueError(f"Invalid transmitter or RF launch target {name}/{target_w:g} W")
        x = unit_rms(x)
        cached = self._from_cache(name,x,target_w,seed)
        if cached is not None:
            return cached
        peak = float(np.max(abs(x)))
        gain_nom = np.sqrt(target_w/self.peak_w)
        gain_max = (1-1e-12)/peak
        if gain_nom > gain_max:
            raise ValueError(f"Target waveform requires commands outside the calibrated unit disk at {target_w:g} W")
        responses = {}

        def objective(gain):
            if gain not in responses:
                if name in self.references:
                    w1,w2 = self.references[name].drives(gain*x)
                    saturated = False
                else:
                    w1,w2,stats = self.models[name].predict_fixed(gain*x,bits=18,frac=14,folded=True)
                    saturated = any(stats[k] for k in SATURATION_FIELDS)
                responses[gain] = (self.pa.forward(w1,w2),saturated)
            return float(np.mean(responses[gain][0]["p_out_w"])-target_w)

        err = objective(gain_nom)
        if abs(err)>TOL_W:
            if err<0:
                low,high = gain_nom,min(1.12*gain_nom,gain_max)
                while objective(high)<0 and high<gain_max:
                    high = min(1.12*high,gain_max)
            else:
                low,high = 0.85*gain_nom,gain_nom
                while objective(low)>0 and low>1e-6:
                    low *= .75
            if objective(low)*objective(high)>0:
                raise ValueError(f"{name}: unable to bracket {target_w:.3f} W within command domain")
            brentq(objective,low,high,xtol=2e-9)
        gain = min(responses,key=lambda g:abs(objective(g)))
        result,saturated = responses[gain]
        if saturated or not valid(result) or abs(objective(gain))>TOL_W:
            raise ArithmeticError(f"{name}: fixed-point saturation, unsafe PA output or launch mismatch at {target_w:.3f} W")
        return result,gain


def active_bins(y):
    return np.fft.fft(y.reshape(-1,FFT),axis=-1)[:,TONES].ravel()


def per_record(seed, name, power, x, result, gain):
    target = np.sqrt(power)*x
    wanted = active_bins(target)
    output = active_bins(result["y"])
    c = np.vdot(wanted,output)/np.vdot(wanted,wanted)
    pout,pin,drain = (float(np.mean(result[k])) for k in ("p_out_w","p_in_w","p_dc_w"))
    se = lambda x:float(np.sum(abs(x)**2))
    return dict(seed=seed,method=name,target_w=power,rf_output_w=pout,launch_error_w=pout-power,
                launch_gain=gain,command_dbfs=20*np.log10(gain),mean_input_w=pin,drain_w=drain,
                de_pct=100*pout/drain,pae_pct=100*(pout-pin)/drain,
                n_samples=len(x),n_active_tones=len(wanted),evm_error_energy=se(output-c*wanted),
                evm_ref_energy=se(c*wanted),nmse_error_energy=se(result["y"]-target),
                nmse_ref_energy=se(target),evm_pct=100*np.sqrt(se(output-c*wanted)/se(c*wanted)),
                nmse_db=10*np.log10(se(result["y"]-target)/se(target)),
                aux_on_samples=int(np.count_nonzero(result["idc2_a"]>1e-12)),
                aux_on_pct=100*np.mean(result["idc2_a"]>1e-12),min_vds_v=float(np.min(result["vds_min_v"])),
                max_pin1_w=float(np.max(result["pin1_w"])),max_pin2_w=float(np.max(result["pin2_w"])),
                unsafe=int(np.count_nonzero(~result["safe"])),
                overdrive=int(np.count_nonzero(np.maximum(result["pin1_w"],result["pin2_w"])>1+1e-10)))


def process_seed(seed, powers, cache_path):
    tx = OPATransmitters(cache_path=cache_path)
    with np.load(SOURCE/f"waveforms_{seed}.npz",allow_pickle=False) as npz:
        x = unit_rms(npz["x"])
    rows, failures, capture = [], [], {f"x__{seed}":x}
    for power in powers:
        for name in METHODS:
            try:
                r,g = tx.at_launch(name,x,power,seed)
            except (ArithmeticError,ValueError) as exc:
                failures.append(dict(seed=seed,method=name,target_w=power,reason=str(exc)))
                continue
            row = per_record(seed,name,power,x,r,g)
            rows.append(row)
            prefix = profile_key(name,seed,power)
            capture.update({f"{prefix}__{key}":r[key] for key in CAPTURE_FIELDS})
            capture[f"{prefix}__gain"] = g
    return rows,failures,capture


def pool(rows,powers):
    pooled = []
    for p in powers:
        for method in METHODS:
            selected = [r for r in rows if r["target_w"]==p and r["method"]==method]
            if len(selected)!=len(SEEDS):
                raise ValueError(f"Expected all matched {method} records at {p:g} W")
            total = lambda k:sum(float(r[k]) for r in selected)
            pout,pin,pdc = (float(np.mean([r[k] for r in selected]))
                             for k in ("rf_output_w","mean_input_w","drain_w"))
            pooled.append(dict(target_w=p,method=method,n_records=len(selected),rf_output_w=pout,
                               mean_input_w=pin,drain_w=pdc,de_pct=100*pout/pdc,
                               pae_pct=100*(pout-pin)/pdc,
                               evm_pct=100*np.sqrt(total("evm_error_energy")/total("evm_ref_energy")),
                               nmse_db=10*np.log10(total("nmse_error_energy")/total("nmse_ref_energy")),
                               aux_on_pct=100*total("aux_on_samples")/total("n_samples"),
                               min_vds_v=min(r["min_vds_v"] for r in selected),
                               peak_pin1_w=max(r["max_pin1_w"] for r in selected),
                               peak_pin2_w=max(r["max_pin2_w"] for r in selected),
                               maximum_abs_launch_error_w=max(abs(r["launch_error_w"]) for r in selected)))
    return pooled


def q15_response(tx,model,command):
    w1,w2,stats = model.predict_fixed(command,bits=18,frac=14,folded=True)
    if any(stats[key] for key in SATURATION_FIELDS):
        raise ValueError("candidate refit saturated the fixed-point arithmetic")
    result = tx.pa.forward(w1,w2)
    if not valid(result):
        raise ValueError("candidate refit violated the PA domain")
    return result


def refit_record_blocks(seeds,gain):
    blocks=[]
    for seed in seeds:
        command=gain*unit_rms(waveform(seed,4))
        # A deterministic record-level backoff retains real OFDM crest statistics.
        command*=min(1.,.98/float(np.max(abs(command))))
        blocks.append(command)
    return blocks


def compressed_training(command_blocks,reference):
    _,_,terms,slots=_layout("R4")
    systems=[]
    for t in range(2):
        matrices,targets=[],[]
        for x in command_blocks:
            c,d,q=state(*commands(x))
            own,other=(c,d) if t==0 else (d,c)
            desired=reference.drives(x)
            matrices.append(_design(own,other,q,terms,slots))
            targets.append((desired[0]+(-1)**t*desired[1])/2)
        design=np.vstack(matrices)
        target=np.hstack(targets)
        rms=np.sqrt(np.mean(abs(design)**2,axis=0))
        scaled=design/rms
        re,im=scaled.real,scaled.imag
        real_design=np.block([[re,-im],[im,re]])
        real_target=np.r_[target.real,target.imag]
        qmat,rmat=np.linalg.qr(real_design,mode="reduced")
        systems.append((rmat,qmat.T @ real_target,rms,len(design)))
    return systems


def refit_coefficients(systems,ridge):
    coefficients=[]
    for r,z,rms,n in systems:
        d=len(rms)
        penalty=np.sqrt(n*ridge)*np.eye(2*d)
        bounds=REFIT_COMPONENT_LIMIT*np.r_[rms,rms]
        result=lsq_linear(np.vstack([r,penalty]),np.r_[z,np.zeros(2*d)],
                          bounds=(-bounds,bounds),method="bvls",tol=1e-11)
        if not result.success:
            raise ArithmeticError("Constrained R4 coefficient fit failed")
        coefficients.append((result.x[:d]+1j*result.x[d:])/rms)
    coefficients=np.stack(coefficients)
    return SSMFModel("R4",coefficients[:,:16].reshape(2,4,4),coefficients[:,16:],ridge)


def refit_power(power):
    """Refit both paths at one power using independent OFDM training/validation records."""
    tx=OPATransmitters(cache_path=None)
    gain=np.sqrt(power/tx.peak_w)
    training=refit_record_blocks(REFIT_TRAIN,gain)
    validation=refit_record_blocks(REFIT_VALIDATION,gain)
    rows,selection=[],[]
    for name,teacher in zip(METHODS[2:],METHODS[:2]):
        systems=compressed_training(training,tx.references[teacher])
        candidates=[]
        for ridge in REFIT_RIDGES:
            model=refit_coefficients(systems,ridge)
            error=0.
            try:
                for command in validation:
                    response=q15_response(tx,model,command)
                    error+=np.sum(abs(response["y"]-np.sqrt(tx.peak_w)*command)**2)
            except ValueError:
                continue
            candidates.append((float(error),ridge,model))
        if not candidates:
            raise ArithmeticError(f"No safe representable refit for {teacher} at {power:g} W")
        error,ridge,model=min(candidates,key=lambda item:item[:2])
        tx.models[name]=model
        selection.append(dict(target_w=power,method=name,ridge=ridge,validation_error_energy=error))
        for seed in SEEDS:
            with np.load(SOURCE/f"waveforms_{seed}.npz",allow_pickle=False) as saved:
                x=unit_rms(saved["x"])
            response,scale=tx.at_launch(name,x,power)
            rows.append(per_record(seed,name,power,x,response,scale))
    return rows,selection


def try_refit(power):
    try:
        rows,selection=refit_power(power)
    except (ArithmeticError,ValueError) as exc:
        return [],[],dict(target_w=power,reason=str(exc))
    return rows,selection,None


def draw(rows,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import ScalarFormatter

    plt.rcParams.update({"font.family":"serif","font.serif":["Times New Roman","STIXGeneral"],
                         "mathtext.fontset":"stix","pdf.fonttype":42,"font.size":8.5,
                         "axes.labelsize":8.5,"xtick.labelsize":8,"ytick.labelsize":8})
    fig,axes=plt.subplots(2,2,figsize=(7.16,4.60),sharex=True,layout="constrained")
    styles=[("#315b7d","o","-"),("#ac4827","s","-"),
            ("#315b7d","^","--"),("#ac4827","D","--")]
    panels=(("de_pct","Drain efficiency (%)"),("pae_pct","Power-added efficiency (%)"),
            ("drain_w","Drain dc power (W)"),("evm_pct","Occupied-tone EVM (%)"))
    for i,(ax,(key,label)) in enumerate(zip(axes.flat,panels)):
        ax.set_title(f"({chr(97+i)})",loc="left",fontsize=9,pad=3)
        ax.set_ylabel(label)
        ax.grid(axis="y",linewidth=.4,color=".85")
        ax.tick_params(direction="in",top=True,right=True)
        for method,title,(color,marker,line) in zip(METHODS,LABELS,styles):
            group=[r for r in rows if r["method"]==method]
            ax.plot([r["target_w"] for r in group],[r[key] for r in group],color=color,
                    marker=marker,linestyle=line,lw=1.05,ms=3.8,mfc="white",label=title)
        if i>=2:
            ax.set_xlabel("Matched mean RF output power (W)")
            ax.set_xticks(sorted({r["target_w"] for r in rows}))
        if key=="evm_pct":
            ax.set_yscale("log")
        else:
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        if i==0:
            ax.legend(loc="best",ncol=2,frameon=True,framealpha=.92,fancybox=False,
                      handlelength=1.6,columnspacing=.7,fontsize=7)
    out.mkdir(parents=True,exist_ok=True)
    fig.savefig(out/"fig11_opa_matched_output.pdf")
    fig.savefig(out/"fig11_opa_matched_output.png",dpi=600)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers",type=float,nargs="+",default=list(POWERS))
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--out",type=Path,default=DATA)
    parser.add_argument("--refit",type=float,nargs="+",default=[],
                        help="Run a separate local-power sensitivity with both R4 models retrained")
    args = parser.parse_args()
    powers=tuple(sorted(set(args.powers)))
    if not np.all(np.isfinite(powers)) or min(powers)<=0 or args.workers<1:
        parser.error("Positive finite powers and at least one worker are required")
    args.out.mkdir(parents=True,exist_ok=True)
    archive_path=args.out/CACHE_PATH.name
    with ProcessPoolExecutor(max_workers=min(args.workers,len(SEEDS))) as executor:
        blocks=list(executor.map(process_seed,SEEDS,[powers]*len(SEEDS),[archive_path]*len(SEEDS)))
    records = [r for rows,_,_ in blocks for r in rows]
    failures = [r for _,flags,_ in blocks for r in flags]
    accepted = [p for p in powers if not any(r["target_w"]==p for r in failures)]
    if not accepted:
        raise ArithmeticError(f"No completely matched launch point: {failures}")
    records = sorted((r for r in records if r["target_w"] in accepted),
                     key=lambda r:(r["target_w"],METHODS.index(r["method"]),r["seed"]))
    results=pool(records,accepted)
    archive={key:value for _,_,d in blocks for key,value in d.items()}
    export_csv(args.out/"opa_matched_records.csv",records)
    export_csv(args.out/"opa_matched_summary.csv",results)
    temporary=archive_path.with_suffix(".tmp.npz")
    np.savez_compressed(temporary,**archive)
    temporary.replace(archive_path)
    meta=dict(requested_w=powers,accepted_w=accepted,failed=failures,
              source_files=fingerprints(),
              reference="sqrt(target W) times unit-RMS record",
              matched_power_tolerance_w=TOL_W,sample_rate_hz=FS,fft=FFT,active=ACTIVE,
              seeds=SEEDS,mode="frozen R4 36 complex coefficients, 18/14 coefficients, Q1.15 I/O",
              aux_conduction="idc2_a > 1e-12 A",
              maximum_abs_launch_error_w=max(r["maximum_abs_launch_error_w"] for r in results))
    (args.out/"opa_matched_manifest.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n",
                                                       encoding="utf-8")
    draw(results,PAPER/"figures")
    print(f"Matched {len(accepted)} complete power levels and {len(records)} waveforms. Excluded {failures}")
    if args.refit:
        selected_powers=tuple(sorted(set(args.refit)))
        if any(p not in accepted for p in selected_powers):
            parser.error("Refit powers must take values from the accepted frozen sweep")
        with ProcessPoolExecutor(max_workers=min(args.workers,len(selected_powers))) as executor:
            refit=list(executor.map(try_refit,selected_powers))
        refit_rows = [r for rows,_,_ in refit for r in rows]
        successful=sorted({r["target_w"] for r in refit_rows})
        rejected=[failure for _,_,failure in refit if failure is not None]
        refit_meta=dict(train_seeds=REFIT_TRAIN,validation_seeds=REFIT_VALIDATION,
                        requested_w=selected_powers,accepted_w=successful,rejected=rejected,
                        selection=[r for _,selected,_ in refit for r in selected],
                        regularization_grid=REFIT_RIDGES,component_limit=REFIT_COMPONENT_LIMIT,
                        training_validation_command_peak_cap=.98,source_files=meta["source_files"])
        (args.out/"opa_matched_refit_manifest.json").write_text(json.dumps(refit_meta,indent=2)+"\n",
                                                                encoding="utf-8")
        if not refit_rows:
            raise ArithmeticError(f"No refit passed at the requested powers: {rejected}")
        # Use the same per-power pooled definitions as the frozen check.
        reference_rows=[r for r in records if r["method"] in METHODS[:2]]
        summary=pool([*reference_rows,*refit_rows],successful)
        export_csv(args.out/"opa_matched_refit_records.csv",refit_rows)
        export_csv(args.out/"opa_matched_refit_summary.csv",[r for r in summary if r["method"] in METHODS[2:]])
        print(f"Local refit of {len(refit_rows)} waveforms. Rejected {rejected}")


if __name__ == "__main__":
    main()
