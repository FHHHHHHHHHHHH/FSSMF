"""Six-transmitter, equal-launch-power SWIPT comparison and finite-grid selection."""
import argparse
import json
import math
import os
from pathlib import Path
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT.parent
sys.path.insert(0, str(CORE))
from experiment import ACTIVE, FFT, FS, export_csv, waveform
from rf_model import OPA
from sources.rectifier_model import NonlinearRectifierModel
from ssmf_operator import SSMFModel

SOURCE = CORE / "results"
PTS = 0.40
LOSS_DB = 30.
ETA_DRIVER = .40
MU = 1.25
NO_SPLIT_SNR_DB = 24.
MC_TRIALS = 64
SPLITS = (.05, .1, .2, .3, .4, .5, .6, .7, .8, .85, .9, .95)
SEEDS = (8101, 8102, 8103)
TONES = np.r_[np.arange(-ACTIVE//2, 0), np.arange(1, ACTIVE//2+1)]
METHODS = ("ab_ofdm", "ab_dpd", "ab_mu_dpd", "opa_linear", "opa_equal_r4", "opa_mixed_r4")


def phase(x):
    return np.exp(1j*np.angle(x))


def compand(x, anchor):
    return phase(x)*anchor*np.log1p(MU*abs(x)/anchor)/math.log1p(MU)


def expand(x, anchor):
    return phase(x)*anchor*np.expm1(math.log1p(MU)*abs(x)/anchor)/MU


def gain_adjusted_noise(x, anchor):
    """Average first-order inverse-noise ratio after equal-launch normalization."""
    q = abs(x)/anchor
    c = compand(x, anchor)
    jr = math.log1p(MU)*(1+MU*q)/MU
    jt = np.divide(abs(x), abs(c), out=np.full_like(q, math.log1p(MU)/MU), where=abs(c)>0)
    normalization = np.mean(abs(c)**2)/np.mean(abs(x)**2)
    return float(normalization*np.mean((jr**2+jt**2)/2))


def active_bins(y):
    return np.fft.fft(y.reshape(*y.shape[:-1], -1, FFT), axis=-1)[..., TONES].reshape(*y.shape[:-1], -1)


def quality(x, y):
    gain = np.vdot(x, y)/np.vdot(x, x)
    reference = float(np.sum(abs(gain*x)**2))
    error = float(np.sum(abs(y-gain*x)**2))
    corrected = y/gain
    errors = int(np.count_nonzero((x.real>=0)!=(corrected.real>=0))
                 +np.count_nonzero((x.imag>=0)!=(corrected.imag>=0)))
    return reference, error, errors, 2*x.size


def acpr(y):
    f, psd = welch(y, fs=FS, nperseg=FFT, noverlap=FFT//2, window="hann",
                   return_onesided=False, detrend=False)
    bins = np.rint(f*FFT/FS).astype(int)
    half = ACTIVE//2
    main = float(np.sum(psd[abs(bins)<=half]))
    left = float(np.sum(psd[(bins>=-3*half-1)&(bins<-half)]))
    right = float(np.sum(psd[(bins>half)&(bins<=3*half+1)]))
    return main, left, right


def rf_dc(response):
    return tuple(float(np.mean(response[k])) for k in ("p_out_w", "p_in_w", "p_dc_w"))


def valid(response):
    return bool(np.all(response["safe"])
                and max(np.max(response["pin1_w"]),np.max(response["pin2_w"]))<=1+1e-10)


def match_launch(evaluate, lower, upper, target):
    cache = {}

    def residual(scale):
        if scale not in cache:
            cache[scale] = evaluate(scale)
        return float(np.mean(cache[scale]["p_out_w"]))-target

    brentq(residual, lower, upper, xtol=2e-10)
    scale, data = min(cache.items(), key=lambda item: abs(np.mean(item[1]["p_out_w"])-target))
    mismatch = abs(np.mean(data["p_out_w"])-target)
    if mismatch > 3e-5 or not valid(data):
        raise ArithmeticError(f"Launch match/OPA domain failed, error {mismatch:g} W")
    return scale, data


class Transmitters:
    def __init__(self):
        self.pa = OPA()
        self.equal = SSMFModel.load(SOURCE/"balanced_R4.npz")
        self.mixed = SSMFModel.load(SOURCE/"R4.npz")
        load = np.linspace(0., 1/np.sqrt(2), 401)
        ref = self.pa.forward(load, 0.)
        unsafe = (~ref["safe"]) | (ref["vds_min_v"] < .45)
        unsafe[1:] |= np.diff(ref["p_out_w"])<=0
        k = int(np.flatnonzero(unsafe)[0])
        a = abs(ref["y"][:k])
        a[0] = 0.
        angle = np.unwrap(np.angle(ref["y"][:k]))
        angle[0] = angle[1]
        self.ab_amp = PchipInterpolator(a, load[:k], extrapolate=False)
        self.ab_phase = PchipInterpolator(a, angle, extrapolate=False)
        self.ab_limit = float(a[-1])
        self.ab_drive_limit = float(load[k-1])
        self.ab_rot = np.exp(-1j*angle[1])
        self.opa_half = np.exp(1j*np.deg2rad(20))
        self.opa_rot = np.exp(-1j*np.angle(self.pa.forward(.08*self.opa_half, .08*self.opa_half.conj())["y"]))

    def digital(self, x, model):
        w1,w2,stats = model.predict_fixed(x,bits=18,frac=14,folded=True)
        keys = ("coefficient_clipped_components","input_saturation","feature_saturation",
                "horner_saturation","accumulator_overflow","output_saturation")
        if any(stats[k] for k in keys):
            raise ArithmeticError("R4 fixed-point saturation")
        return self.pa.forward(w1,w2)

    def at_launch(self, name, x, target):
        anchor = float(np.max(abs(x)))
        if name in ("ab_dpd","ab_mu_dpd"):
            shaped = compand(x,anchor) if name=="ab_mu_dpd" else x
            def evaluate(launch):
                v = launch*shaped
                return self.pa.forward(self.ab_amp(abs(v))*phase(v)*np.exp(-1j*self.ab_phase(abs(v))), 0.)
            launch, result = match_launch(evaluate, .0001, .999*self.ab_limit/anchor, target)
            return result, launch
        if name=="ab_ofdm":
            evaluate = lambda gain:self.pa.forward(gain*x*self.ab_rot, 0.)
            upper = .999*self.ab_drive_limit/anchor
        elif name=="opa_linear":
            evaluate = lambda gain:self.pa.forward(gain*x*self.opa_rot*self.opa_half,
                                                    gain*x*self.opa_rot*self.opa_half.conj())
            upper = .44/anchor
        else:
            model = self.equal if name=="opa_equal_r4" else self.mixed
            evaluate = lambda gain:self.digital(gain*x,model)
            upper = .9/anchor
        _, result = match_launch(evaluate, .015, upper, target)
        return result, None


def summarize_same_launch(tx, rect, splits):
    channel = 10**(-LOSS_DB/10)
    noise_w = channel*PTS*(FFT/ACTIVE)*10**(-NO_SPLIT_SNR_DB/10)
    rows, trade, jacobian = [], [], []
    for seed in SEEDS:
        with np.load(SOURCE/f"waveforms_{seed}.npz") as saved:
            x = saved["x"]
        rms = np.sqrt(np.mean(abs(x)**2))
        x = x/rms
        wanted = active_bins(x)
        anchor = float(np.max(abs(x)))
        jacobian.append(dict(seed=seed,mu=MU,first_order_noise_ratio=gain_adjusted_noise(x,anchor)))
        rng = np.random.default_rng(seed+61000)
        noise = (rng.normal(size=(MC_TRIALS,len(x))) + 1j*rng.normal(size=(MC_TRIALS,len(x))))*np.sqrt(noise_w/2)
        for name in METHODS:
            result, launch = tx.at_launch(name,x,PTS)
            y = result["y"]
            pout,pin,pdc = rf_dc(result)
            loudness, left, right = acpr(y)
            clean = expand(y/launch,anchor) if name=="ab_mu_dpd" else y
            wanted_power, clean_error, _, _ = quality(wanted,active_bins(clean))
            rows.append(dict(seed=seed,method=name,tx_w=pout,pin_w=pin,drain_w=pdc,
                             driver_w=pin/ETA_DRIVER,min_vds_v=float(np.min(result["vds_min_v"])),
                             evm_ref= wanted_power, evm_error=clean_error,welch_main=loudness,
                             welch_left=left,welch_right=right))
            for rho in splits:
                receive = np.sqrt(channel*(1-rho))*y + noise
                if launch is not None and name=="ab_mu_dpd":
                    receive = expand(receive/(np.sqrt(channel*(1-rho))*launch),anchor)
                symbols = active_bins(receive)
                rec = np.array([quality(wanted,s) for s in symbols])
                _,rx_dc,rx_rf = rect.harvest_from_waveform(np.sqrt(channel*rho)*y)
                trade.append(dict(seed=seed,method=name,rho=rho,rx_dc_w=rx_dc,rx_rf_w=rx_rf,
                                  signal_power=float(rec[:,0].sum()),error_power=float(rec[:,1].sum()),
                                  bit_errors=int(rec[:,2].sum()),bits=int(rec[:,3].sum())))
    return rows, trade, jacobian


def pool(launch, trade):
    detail, per_method = [], []
    for name in METHODS:
        rows = [r for r in launch if r["method"]==name]
        avg = lambda k:float(np.mean([r[k] for r in rows]))
        pout, pdc = avg("tx_w"), avg("drain_w")
        for rho in sorted({r["rho"] for r in trade}):
            group = [r for r in trade if r["method"]==name and r["rho"]==rho]
            total = lambda k:sum(r[k] for r in group)
            rx, rf = total("rx_dc_w")/len(group), total("rx_rf_w")/len(group)
            eh, de = 100*rx/rf, 100*pout/pdc
            details = dict(method=name,rho=rho,tx_w=pout,drain_w=pdc,driver_w=avg("driver_w"),
                           de_pct=de,eh_pct=eh,product_pct=de*eh/100,rx_dc_w=rx,rx_rf_w=rf,
                           tx_drain_dc_dc_pct=100*rx/pdc,tx_drain_and_driver_dc_dc_pct=100*rx/(pdc+avg("driver_w")),
                           sinr_db=10*np.log10(total("signal_power")/total("error_power")),
                           ber=total("bit_errors")/total("bits"),bit_errors=total("bit_errors"),bits=total("bits"))
            detail.append(details)
            if rho==.5:
                per_method.append({**details,"pae_pct":100*(pout-avg("pin_w"))/pdc,
                                   "noiseless_evm_pct":100*np.sqrt(avg("evm_error")/avg("evm_ref")),
                                   "acpr_worst_dbc":10*np.log10(max(avg("welch_left"),avg("welch_right"))/avg("welch_main"))})
    return per_method,detail


def fractional(tx, rect):
    level_pairs = []
    losses = (25., LOSS_DB, 40.)
    for seed, count, label in [(7302,3,"validation"), *[(s,4,"test") for s in SEEDS]]:
        x0 = waveform(seed,count)
        for dbfs in np.arange(-21.,-9.5,.5):
            x = x0/np.sqrt(np.mean(abs(x0)**2))*10**(dbfs/20)
            if np.max(abs(x))>1:
                continue
            y = tx.digital(x,tx.mixed)
            pout,pin,pdc = rf_dc(y)
            nmse = 10*np.log10(np.mean(abs(y["y"]-np.sqrt(20)*x)**2)/np.mean(20*abs(x)**2))
            supply = pdc+pin/ETA_DRIVER
            bounds_ok = valid(y) and nmse<=-20 and supply<=7 and float(np.min(y["vds_min_v"]))>=.45
            for loss in losses:
                _, dc, _ = rect.harvest_from_waveform(np.sqrt(10**(-loss/10)*.5)*y["y"])
                level_pairs.append(dict(seed=seed,split=label,path_loss_db=loss,level_dbfs=float(dbfs),
                                        pout_w=pout,load_w=dc,supply_w=supply,nmse_db=float(nmse),
                                        eligible=bool(bounds_ok and dc>=10e-6),ratio_pct=100*dc/supply))
    reports = []
    for loss in losses:
        choices = [r for r in level_pairs if r["split"]=="validation" and r["eligible"] and r["path_loss_db"]==loss]
        if not choices:
            raise ValueError(f"No validation candidates meet the constraints at {loss:g} dB loss")
        lam, history = 0., []
        for _ in range(2+len(choices)):
            choice = max(choices,key=lambda a:a["load_w"]-lam*a["supply_w"])
            gap = choice["load_w"]-lam*choice["supply_w"]
            history.append(dict(lambda_in=float(lam),selected_dbfs=choice["level_dbfs"],residual_w=float(gap)))
            if abs(gap)<1e-13:
                break
            lam = choice["load_w"]/choice["supply_w"]
        winner = max(choices,key=lambda a:a["ratio_pct"])
        if choice["level_dbfs"] != winner["level_dbfs"]:
            raise ArithmeticError("Fractional iteration disagrees with exhaustive validation ranking")
        reports.append(dict(path_loss_db=loss,solution=choice,history=history,n_feasible=len(choices),
                           precalculated_max_harvest=max(choices,key=lambda a:a["load_w"]),
                           heldout=[r for r in level_pairs if r["split"]=="test" and r["path_loss_db"]==loss
                                    and r["level_dbfs"]==choice["level_dbfs"]]))
    return level_pairs, reports


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=ROOT/"data")
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    tx, rect=Transmitters(),NonlinearRectifierModel()
    raw, trade, noise = summarize_same_launch(tx,rect,SPLITS)
    rows, splits=pool(raw,trade)
    level, report = fractional(tx,rect)
    for name, data in (("system_seed",raw),("system_receiver_seed",trade),("system_six",rows),
                       ("system_split",splits),("system_fractional",level),("system_noise_jacobian",noise)):
        export_csv(args.out/(name+".csv"),data)
    (args.out/"system_conditions.json").write_text(json.dumps(dict(target_tx_w=PTS,loss_db=LOSS_DB,
        mu=MU,driver_efficiency=ETA_DRIVER,rho=SPLITS,trials=MC_TRIALS,
        no_split_inband_awgn_snr_db=NO_SPLIT_SNR_DB,seeds=SEEDS,
        model="AB-only shares main transistor/combiner of same cold OPA; inverse is a 1-D LUT",
        fractional=report),indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"{len(raw)} matched transmit records and {len(trade)} receive records.")
    print("Fractional validation winners:", [(r["path_loss_db"],r["solution"]["level_dbfs"]) for r in report])


if __name__=="__main__":
    main()
