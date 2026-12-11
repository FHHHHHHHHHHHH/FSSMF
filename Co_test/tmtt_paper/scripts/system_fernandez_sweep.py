"""Compare literature SSPA and OPA at several matched *actual* RF launch powers."""
import argparse
import hashlib
import json
from pathlib import Path

from system_sweep import (SOURCE, ROOT, CORE, SEEDS, SPLITS, MC_TRIALS, LOSS_DB, MU,
                          NO_SPLIT_SNR_DB, FFT, ACTIVE, np, brentq,
                          OPA, NonlinearRectifierModel, active_bins, acpr, quality,
                          compand, expand, match_launch, rf_dc, export_csv, valid)
from fernandez_pa import FernandezPA
from opa_matched_power import OPATransmitters


POWERS = (.4, .8, 1.2, 1.6, 2.0, 2.4)
POWER_TOLERANCE_W = 20e-6  # The deployed R4 changes launch power in discrete steps.
P_SAT_W = 20.
REF_SNR_W = 2.
EVM_LIMIT_PCT = 8.
ACPR_LIMIT_DBC = -18.
METHODS = ("sspa_ofdm", "sspa_dpd", "sspa_mu_dpd", "opa_linear", "opa_equal_r4", "opa_mixed_r4")


class Transmitters:
    def __init__(self, dpd_weight):
        self.opa = OPATransmitters()
        self.radio = OPA()
        self.sspa = FernandezPA(p_sat_w=P_SAT_W)
        self.dpd_diagnostics = self.sspa.fit_dpd(weight=dpd_weight)
        self.half = np.exp(1j*np.deg2rad(20.))
        anchor = self.radio.forward(.08*self.half,.08*self.half.conj())
        self.rot = np.exp(-1j*np.angle(anchor["y"]))

    def sspa_launch(self, method, x, target):
        anchor = float(np.max(abs(x)))
        shaped = compand(x,anchor) if method=="sspa_mu_dpd" else x
        predistort = method != "sspa_ofdm"

        def input_at(gain):
            desired = gain*shaped
            return self.sspa.predistort(desired) if predistort else desired

        def power_error(gain):
            return float(np.mean(abs(self.sspa.forward(input_at(gain)))**2)-target)

        # Drive is dimensionless at the Rapp model plane. DPD fits over a
        # bounded interval of desired normalized output envelope magnitudes.
        upper = (self.sspa.dpd_target_amp_max if predistort else 4.)/np.max(abs(shaped))
        gain = float(brentq(power_error, .0001, upper, xtol=1e-12))
        drive = input_at(gain)
        y = self.sspa.forward(drive)
        calibration_gain = np.sqrt(P_SAT_W)*gain
        return dict(y=y,p_out_w=abs(y)**2,rapp_ibo_db=-10*np.log10(np.mean(abs(drive)**2)),
                    rapp_peak_input=float(np.max(abs(drive)))), gain, calibration_gain

    def at_launch(self, method, x, target, seed):
        if method.startswith("sspa_"):
            return self.sspa_launch(method,x,target)
        if method=="opa_linear":
            def evaluate(gain):
                u = gain*x*self.rot
                return self.radio.forward(u*self.half,u*self.half.conj())
            # The +40 degree equal drive path reaches the nominal power range.
            upper = .999/(np.sqrt(2)*np.max(abs(x)))
            gain, result = match_launch(evaluate,.0001,upper,target)
            return result,gain,None
        result, gain = self.opa.at_launch(method,x,target,seed=seed)
        return result,gain,None


def demodulate(wanted, received):
    """Vectorized version of the common one-tap effective SINR/BER estimator."""
    gains = (received@wanted.conj())/np.vdot(wanted,wanted)
    ideal = gains[:,None]*wanted
    error = np.sum(abs(received-ideal)**2)
    signal = np.sum(abs(ideal)**2)
    corrected = received/gains[:,None]
    errors = np.count_nonzero((wanted.real>=0)!=(corrected.real>=0))
    errors += np.count_nonzero((wanted.imag>=0)!=(corrected.imag>=0))
    return float(signal),float(error),int(errors),2*received.size


def experiment(tx, rect, powers):
    path_gain = 10**(-LOSS_DB/10)
    # This one fixed receive noise power is used at all the launch powers.
    noise_w = path_gain*REF_SNR_W*(FFT/ACTIVE)*10**(-NO_SPLIT_SNR_DB/10)
    raw, receive = [], []
    for seed in SEEDS:
        with np.load(SOURCE/f"waveforms_{seed}.npz",allow_pickle=False) as saved:
            x = saved["x"]
        x /= np.sqrt(np.mean(abs(x)**2))
        wanted = active_bins(x)
        peak = float(np.max(abs(x)))
        rng = np.random.default_rng(seed+61000)
        z = (rng.normal(size=(MC_TRIALS,len(x)))+1j*rng.normal(size=(MC_TRIALS,len(x))))*np.sqrt(noise_w/2)
        for target in powers:
            for name in METHODS:
                result,gain,calibration_gain = tx.at_launch(name,x,target,seed)
                y = result["y"]
                pout = float(np.mean(result["p_out_w"]))
                if abs(pout-target)>POWER_TOLERANCE_W:
                    raise ArithmeticError(f"{seed}/{target:g}/{name}: matched output differs by {pout-target:g} W")
                is_opa = name.startswith("opa_")
                if is_opa and not valid(result):
                    raise ArithmeticError(f"{seed}/{target:g}/{name}: invalid OPA state")
                if not is_opa and np.max(result["p_out_w"])>P_SAT_W+1e-10:
                    raise ArithmeticError("Rapp model exceeded its output saturation limit")
                clean = expand(y/calibration_gain,peak) if name=="sspa_mu_dpd" else y
                ref,dev,_,_ = quality(wanted,active_bins(clean))
                main,left,right = acpr(y)
                _, pin, dc = rf_dc(result) if is_opa else (pout,None,None)
                evm = 100*np.sqrt(dev/ref)
                acpr_max = 10*np.log10(max(left,right)/main)
                raw.append(dict(seed=seed,target_tx_w=target,method=name,tx_w=pout,
                                launch_error_w=pout-target,tx_peak_w=float(np.max(abs(y)**2)),
                                launch_gain=gain,input_rf_port_w=pin,drain_w=dc,
                                class_a_convention_dc_w=None if is_opa else tx.sspa.class_a_dc_w,
                                c_active_pct=100*float(np.mean(result["idc2_a"]>1e-12)) if is_opa else None,
                                min_vds_v=float(np.min(result["vds_min_v"])) if is_opa else None,
                                normalized_rapp_ibo_db=result.get("rapp_ibo_db"),
                                normalized_rapp_peak=result.get("rapp_peak_input"),
                                evm_reference_energy=ref,evm_residual_energy=dev,
                                noiseless_evm_pct=evm,welch_main=main,welch_left=left,
                                welch_right=right,acpr_worst_dbc=float(acpr_max),
                                waveform_constraints_pass=bool(evm<=EVM_LIMIT_PCT and acpr_max<=ACPR_LIMIT_DBC)))
                for rho in SPLITS:
                    channel_amp = np.sqrt(path_gain*(1-rho))
                    rx = channel_amp*y+z
                    if name=="sspa_mu_dpd":
                        rx = expand(rx/(channel_amp*calibration_gain),peak)
                    signal,error,errors,bits = demodulate(wanted,active_bins(rx))
                    _,rx_dc,rx_rf = rect.harvest_from_waveform(np.sqrt(path_gain*rho)*y)
                    if not 0<=rx_dc<=rx_rf:
                        raise ArithmeticError("Invalid harvested power balance")
                    receive.append(dict(seed=seed,target_tx_w=target,method=name,rho=rho,
                                        rx_dc_w=rx_dc,rx_rf_w=rx_rf,signal_energy=signal,
                                        residual_energy=error,bit_errors=errors,bits=bits))
    return raw,receive


def summarize(raw, receive, powers):
    sweep, selected = [], []
    for target in powers:
        for name in METHODS:
            launch = [r for r in raw if r["method"]==name and r["target_tx_w"]==target]
            avg = lambda k:float(np.mean([r[k] for r in launch]))
            pout = avg("tx_w")
            is_opa = name.startswith("opa_")
            dc = avg("drain_w") if is_opa else avg("class_a_convention_dc_w")
            evm = 100*np.sqrt(avg("evm_residual_energy")/avg("evm_reference_energy"))
            adjacent = 10*np.log10(max(avg("welch_left"),avg("welch_right"))/avg("welch_main"))
            for rho in SPLITS:
                records = [r for r in receive if r["method"]==name and r["target_tx_w"]==target and r["rho"]==rho]
                total = lambda k:sum(r[k] for r in records)
                rx,rx_rf = total("rx_dc_w")/len(records),total("rx_rf_w")/len(records)
                eh = rx/rx_rf
                sinr = 10*np.log10(total("signal_energy")/total("residual_energy"))
                bits,errors = total("bits"),total("bit_errors")
                row = dict(target_tx_w=target,method=name,rho=rho,actual_tx_w=pout,
                           dc_w=dc,dc_scope="OPA drain model" if is_opa else "Class-A illustrative convention",
                           pa_efficiency_pct=100*pout/dc,pae_pct=100*(pout-avg("input_rf_port_w"))/dc if is_opa else None,
                           opa_c_active_pct=avg("c_active_pct") if is_opa else None,rx_dc_w=rx,rx_rf_w=rx_rf,
                           eh_pct=100*eh,pa_times_eh_pct=100*pout/dc*eh,conditioned_pa_to_rx_dc_pct=100*rx/dc,
                           sinr_db=float(sinr),bit_errors=errors,bits=bits,ber=errors/bits,
                           noiseless_evm_pct=float(evm),acpr_worst_dbc=float(adjacent),
                           all_records_waveform_pass=all(r["waveform_constraints_pass"] for r in launch))
                sweep.append(row)
                if rho==.5:
                    selected.append(row)
    return sweep,selected


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=ROOT/"data")
    p.add_argument("--dpd-weight",choices=("cascade","uniform"),default="cascade")
    args=p.parse_args()
    tx=Transmitters(args.dpd_weight)
    raw,detail=experiment(tx,NonlinearRectifierModel(),POWERS)
    sweep,selected=summarize(raw,detail,POWERS)
    args.out.mkdir(exist_ok=True,parents=True)
    for key,rows in (("launch_records",raw),("receiver_records",detail),("split",sweep),("summary",selected)):
        export_csv(args.out/("fernandez_system_"+key+".csv"),rows)
    files=[SOURCE/f"waveforms_{s}.npz" for s in SEEDS]+[SOURCE/"R4.npz",SOURCE/"balanced_R4.npz",
          Path(__file__),Path(__file__).with_name("fernandez_pa.py"),Path(__file__).with_name("opa_matched_power.py")]
    report=dict(reference_doi="10.1109/TGCN.2024.3405627",seeds=SEEDS,target_launch_w=POWERS,
                p_sat_w=P_SAT_W,p_rapp=1.2,mu=MU,loss_db=LOSS_DB,power_splits=SPLITS,
                rho_for_table=.5,reference_launch_for_noise_w=REF_SNR_W,reference_unsplit_snr_db=NO_SPLIT_SNR_DB,
                noise_realizations_per_seed=MC_TRIALS,max_launch_error_w=max(abs(r["launch_error_w"]) for r in raw),
                dpd_weight=args.dpd_weight,dpd_model=tx.dpd_diagnostics,
                waveform_mask=dict(worst_seed_evm_pct_max=EVM_LIMIT_PCT,worst_seed_acpr_dbc_max=ACPR_LIMIT_DBC),
                sha256={f.relative_to(CORE).as_posix():hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
    (args.out/"fernandez_system_manifest.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"{len(raw)} matched launch records, {len(detail)} receiver records, {len(sweep)} pooled results.")
    print(f"Maximum actual launch-power error: {report['max_launch_error_w']:.6g} W")


if __name__=="__main__":
    main()
