"""Reproduce the OPA model, trajectory, cold-waveform and slow-state results."""
import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
from scipy.optimize import brentq
from scipy.signal import welch

PAPER = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PAPER.parent))
from experiment import ACTIVE, FFT, FS, export_csv
from rf_model import OPA
from ssmf_operator import SSMFModel
from trajectory import DriveLaw, Inverse

BLUE = "#0072B2"
ORANGE = "#D55E00"
GREEN = "#007C61"
GRAY = "#626C76"
INK = "#24313B"
SOURCE = PAPER.parent / "results"


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def saved_inv(pa, law_dict, peak):
    law = DriveLaw(**law_dict)
    load = np.linspace(0, 1, 161)
    return Inverse(law, pa.forward(*law.drives(load)), load, peak)


def configure():
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    family = "Times New Roman" if "Times New Roman" in fonts else "STIXGeneral"
    plt.rcParams.update({
        "font.family": "serif", "font.serif": [family], "mathtext.fontset": "stix",
        "font.size": 8.7, "axes.labelsize": 8.8, "axes.titlesize": 9.2,
        "axes.linewidth": 0.67, "xtick.labelsize": 8.2, "ytick.labelsize": 8.2,
        "xtick.direction": "in", "ytick.direction": "in", "legend.fontsize": 7.5,
        "lines.linewidth": 1.18, "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
        "figure.facecolor": "white", "savefig.facecolor": "white",
    })


def save(fig, path):
    fig.savefig(path.with_suffix(".pdf"), metadata={"Creator": "OPA analysis"})
    fig.savefig(path.with_suffix(".png"), dpi=600)
    plt.close(fig)


def title(ax, text):
    ax.set_title(text, loc="left", pad=5)


def grid(ax):
    ax.grid(axis="y", color="0.88", linewidth=0.47)
    ax.set_axisbelow(True)


def textbox(ax, x, y, width, height, text, fill="#EBF3F8"):
    rect = FancyBboxPatch(
        (x, y), width, height, boxstyle="round,pad=0.012,rounding_size=0.014",
        linewidth=.64, edgecolor="#546B79", facecolor=fill, transform=ax.transAxes,
    )
    ax.add_patch(rect)
    ax.text(x+width/2, y+height/2, text, ha="center", va="center", transform=ax.transAxes)


def arrow(ax, x1, y1, x2, y2, *, dashed=False):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), mutation_scale=9, linewidth=.83,
        linestyle="--" if dashed else "-", arrowstyle="-|>", color=INK, transform=ax.transAxes,
    ))


def cv_family(pa, peak, cfg, out):
    # Gate-opening reference at equal drive is evaluated with the loaded PA at +40 degrees.
    mag = np.linspace(0, pa.model.w_ref, 501)
    p = (mag / pa.model.w_ref)**2
    eq = pa.evaluate(p, p, 40)
    alpha = np.array([pa.model.ideal_branch_currents(pa.model.kappa_g*w, pa.h)[1]
                      for w in mag]) * 180/np.pi
    threshold = abs(pa.model.b[1])/pa.model.kappa_g[1]
    export_csv(out/"data"/"rf_conduction.csv", [
        dict(drive_mag=float(w), main_half_angle_deg=float(ang[0]),
             auxiliary_half_angle_deg=float(ang[1]), main_dc_a=float(i1), auxiliary_dc_a=float(i2),
             minimum_drain_v=float(v), safe=bool(safe))
        for w, ang, i1, i2, v, safe in zip(mag, alpha, eq["idc1_a"], eq["idc2_a"],
                                             eq["vds_min_v"], eq["safe"])
    ])

    sym = OPA("symmetric").evaluate(p, p, 40)
    single = pa.evaluate(p, np.zeros_like(p), 0)
    inv = saved_inv(pa, cfg["selected_laws"]["min_supply"], peak)
    mixed = pa.forward(*inv.drives(np.sqrt(np.geomspace(peak*1e-3, peak, 301)/peak)))
    families = {
        "Asymmetric, mixed trajectory": (mixed, GREEN, "-"),
        "Asymmetric, equal amplitude": (eq, BLUE, "--"),
        "Symmetric, equal amplitude": (sym, ORANGE, "-."),
        "Asymmetric, auxiliary off": (single, GRAY, ":"),
    }
    rows = []
    for family, (r, _, _) in families.items():
        pout = r["p_out_w"]
        obo = np.full_like(pout, np.nan)
        np.log10(peak / np.maximum(pout, 1e-30), out=obo)
        obo *= 10
        r["obo_db"] = obo
        usable = r["safe"] & (r["vds_min_v"] >= .45) & (pout >= peak*1e-3) & (pout <= peak*1.0001)
        r["displayed"] = usable
        rows.extend(dict(family=family, pin1_w=float(p1), pin2_w=float(p2), pout_w=float(y),
                         pdc_w=float(dc), drain_efficiency_pct=float(de), obo_db=float(ob),
                         minimum_drain_v=float(v), valid=bool(ok), displayed=bool(shown))
                    for p1, p2, y, dc, de, ob, v, ok, shown in zip(
                        r["pin1_w"], r["pin2_w"], pout, r["p_dc_w"], r["de_pct"], obo,
                        r["vds_min_v"], r["safe"], usable))
    export_csv(out/"data"/"rf_obo.csv", rows)
    return dict(mag=mag, alpha=alpha, eq=eq, threshold=threshold, families=families)


def plot_model(data, out):
    fig = plt.figure(figsize=(7.16, 4.55))
    gs = fig.add_gridspec(2, 2, height_ratios=[.95, 2.05], left=.094, right=.977, top=.963,
                         bottom=.120, wspace=.59, hspace=.48)
    a = fig.add_subplot(gs[0, :])
    a.set_axis_off()
    a.text(0, 1, "(a)  Coupled envelope model", transform=a.transAxes, va="top")
    textbox(a, .02, .35, .15, .36, r"$w_1,w_2$"+"\ncomplex drive")
    textbox(a, .216, .35, .2, .36, "AB/C conduction\n"+r"clipping and $g_m(h)$")
    textbox(a, .462, .35, .225, .36, r"Coupled $Y_{\mathrm{red}}$ solve"+"\nwith knee factor")
    textbox(a, .736, .35, .243, .36, r"$y_{\mathrm{PA}},\, P_{\mathrm{out}},\, P_{\mathrm{DC}}$"+"\n"+r"and branch $P_{\mathrm{diss}}$")
    for p, q in ((.177,.207),(.423,.454),(.696,.729)):
        arrow(a, p, .53, q, .53)
    a.plot([.860, .860, .513], [.34, .125, .125], transform=a.transAxes, ls="--", lw=.75, c=INK)
    arrow(a, .511, .125, .332, .125, dashed=True)
    arrow(a, .332, .125, .332, .339, dashed=True)
    a.text(.605, .16, r"Optional slow state $h$", va="bottom", ha="center", transform=a.transAxes)

    b = fig.add_subplot(gs[1, 0])
    c = fig.add_subplot(gs[1, 1])
    title(b, "(b)  Branch conduction and drain current")
    title(c, "(c)  Drain efficiency in output back-off")
    b2 = b.twinx()
    b.patch.set_alpha(0)
    colors = [BLUE, ORANGE]
    for i, branch in enumerate(("main", "auxiliary")):
        b.plot(data["mag"], data["alpha"][:,i], color=colors[i], linestyle="-", label=branch)
        b2.plot(data["mag"], data["eq"][f"idc{i+1}_a"], color=colors[i], ls="--")
    b.axvline(data["threshold"], lw=.72, ls=":", color=".35")
    b.annotate("Auxiliary onset", (data["threshold"], 35), xytext=(.215, 25),
               fontsize=7.1, arrowprops=dict(arrowstyle="-", lw=.55, color=".35"))
    b.set(xlim=(0,.71), ylim=(0, 187), xlabel=r"Common drive magnitude $|w_i|$",
          ylabel=r"Half-angle $\alpha_i$ (deg)")
    b.set_yticks([0,45,90,135,180])
    b2.set(ylim=(0, .92), ylabel=r"Mean drain current $I_{\mathrm{DC},i}$ (A)")
    handles = [
        Line2D([0],[0], color=BLUE, label="AB main"),
        Line2D([0],[0], color=ORANGE, label="C auxiliary"),
        Line2D([0],[0], color=INK, label=r"$\alpha_i$", linestyle="-"),
        Line2D([0],[0], color=INK, label=r"$I_{\mathrm{DC},i}$", linestyle="--"),
    ]
    b.legend(handles=handles, ncols=2, loc="upper right", frameon=False, columnspacing=.95)
    grid(b)

    for label, (r, color, style) in data["families"].items():
        val = np.where(r["displayed"], r["de_pct"], np.nan)
        c.plot(r["obo_db"], val, c=color, ls=style, label=label)
    c.set(xlim=(30,0), ylim=(0,75), xlabel="Output back-off relative to 20 W (dB)",
          ylabel="Drain efficiency (%)")
    grid(c)
    c.legend(frameon=False, loc="upper left", fontsize=7.0, labelspacing=.24)
    save(fig, out/"figures"/"fig02_forward_model")


def plot_trajectory(pa, peak, out, source):
    with (source/"pointwise_reference.csv").open(encoding="utf-8-sig", newline="") as f:
        points = list(csv.DictReader(f))
    minpa = [r for r in points if r["objective"]=="min_pa" and float(r["target_rf_w"]) == 8.0][0]
    equal = brentq(lambda p: float(pa.evaluate(p,p,40)["p_out_w"])-8., .05,.6, xtol=1e-13)
    configs = [
        (40., equal, equal, "(b)  Equal-amplitude reference", "Equal drive"),
        (float(minpa["phi1_minus_phi2_deg"]), float(minpa["pin1_w"]), float(minpa["pin2_w"]),
         "(c)  Lowest-DC candidate", "Lowest-DC candidate"),
    ]
    coords = np.linspace(0, .66, 133)
    first, second = np.meshgrid(coords, coords)
    pin1 = (first/pa.model.w_ref)**2
    pin2 = (second/pa.model.w_ref)**2
    all_maps, anchors = {}, []
    fig = plt.figure(figsize=(7.16, 4.95))
    gs = fig.add_gridspec(2, 3, height_ratios=[.80,2.8], width_ratios=[1,1,.055],
                         left=.09, right=.915, top=.964, bottom=.105, wspace=.39, hspace=.27)
    diagram = fig.add_subplot(gs[0,:])
    diagram.set_axis_off()
    diagram.text(0, 1, "(a)  Offline trajectory selection and online drive", transform=diagram.transAxes, va="top")
    textbox(diagram, .017, .22, .187, .40, "Output target\n"+r"$s[n]$")
    textbox(diagram, .251, .22, .201, .40, "Constrained search\n"+r"$y_{\mathrm{PA}}\approx s$")
    textbox(diagram, .500, .22, .209, .40, r"Fit $\mathcal{F}_{\mathrm{SSMF}}$"+"\nfrom drive labels")
    textbox(diagram, .757, .22, .224, .40, "Deploy frozen fit\n"+r"$x[n]\mapsto (w_1,w_2)$",
            fill="#ECF5F0")
    for left, right in ((.213,.243),(.46,.491),(.718,.749)):
        arrow(diagram, left, .42, right, .42)

    for idx, (phase,p1,p2,label,tag) in enumerate(configs):
        ax = fig.add_subplot(gs[1,idx])
        a = pa.evaluate(pin1,pin2,phase)
        valid = a["safe"] & (a["vds_min_v"] >= .45)
        levels = np.linspace(0,40,17)
        cf = ax.contourf(first,second,np.ma.array(a["p_dc_w"], mask=~valid),
                         levels=levels, cmap="cividis", extend="max", corner_mask=True)
        # Neutral gray denotes outside the voltage-headroom constraint.
        ax.set_facecolor("#F1F0ED")
        target_contour = ax.contour(first,second,np.ma.array(a["p_out_w"], mask=~valid),
                                   levels=[4,8,12], colors=["#C0D9EC","#F9FEFF","#C0D9EC"],
                                   linewidths=[.8,1.55,.8], linestyles=["--","-","--"],
                                   corner_mask=True)
        ax.clabel(target_contour, fmt=lambda val:f"{int(val)} W", fontsize=7.3, inline=True)
        mag1, mag2 = np.sqrt(p1)*pa.model.w_ref, np.sqrt(p2)*pa.model.w_ref
        r = pa.evaluate(p1,p2,phase)
        if not np.isclose(float(r["p_out_w"]), 8, rtol=0, atol=2e-7) or float(r["vds_min_v"]) < .45:
            raise ArithmeticError("The contour marker missed the audited equal-output point")
        ax.plot(mag1,mag2, marker="D" if idx else "o", ms=5.15, markeredgecolor="white",
                markeredgewidth=.78, color="#E34B1A", zorder=5)
        ax.text(.035,.965, r"$\phi_1-\phi_2=$"+f"{phase:.2f}°", color=INK, ha="left", va="top",
                transform=ax.transAxes, bbox=dict(fc="white", ec="none", alpha=.89, pad=1.8))
        ax.set(xlim=(0,.66),ylim=(0,.66),xlabel=r"Main drive magnitude $|w_1|$")
        ax.set_xticks([0,.2,.4,.6])
        ax.set_yticks([0,.2,.4,.6])
        if idx == 0:
            ax.set_ylabel(r"Auxiliary drive magnitude $|w_2|$")
        title(ax,label)
        all_maps.update({f"{name}_{idx}":a[name] for name in ("p_out_w","p_dc_w","vds_min_v")})
        all_maps[f"valid_{idx}"]=valid
        anchors.append(dict(point=tag, phase_deg=phase, pin1_w=p1,pin2_w=p2,
                            w1_mag=mag1,w2_mag=mag2,pout_w=float(r["p_out_w"]),
                            pdc_w=float(r["p_dc_w"]), de_pct=float(r["de_pct"]),
                            minimum_drain_v=float(r["vds_min_v"])))
    color_axis = fig.add_subplot(gs[1,2])
    bar = fig.colorbar(cf,cax=color_axis, ticks=[0,10,20,30,40])
    bar.set_label("Drain DC power (W)")
    export_csv(out/"data"/"rf_equal_output_points.csv",anchors)
    np.savez_compressed(out/"data"/"rf_contour_maps.npz", drive_magnitude=coords,
                        phases_deg=np.array([c[0] for c in configs]),**all_maps)
    save(fig,out/"figures"/"fig03_trajectory")
    return anchors


def efficiency(y, pdc, pin, target):
    out = float(np.mean(np.abs(y)**2))
    dc = float(np.mean(pdc))
    power_in = float(np.mean(pin))
    eta = out/dc
    nmse = float(np.mean(np.abs(y-target)**2)/np.mean(np.abs(target)**2))
    return dict(rf_out_w=out,rf_in_w=power_in,drain_dc_w=dc,de_pct=100*eta,
                pae_pct=100*(out-power_in)/dc,nmse_db=10*np.log10(nmse))


def trace_psd(y):
    freq, psd = welch(y, fs=FS, window="hann", nperseg=FFT, noverlap=FFT//2, nfft=FFT,
                      return_onesided=False, detrend=False, scaling="density")
    return np.fft.fftshift(freq), np.fft.fftshift(psd)


def linear_records(pa, cfg, out, source):
    peak = cfg["peak_target_w"]
    bw = saved_inv(pa, cfg["selected_laws"]["balanced"], peak)
    peak_drives = bw.drives(np.ones(1))
    models = {key:SSMFModel.load(source/f"{key}.npz") for key in ("FIR", "R4", "FULL")}
    tag_order = ("linear_equal_drive","FIR_float","R4_float","R4_18_14","FULL_float")
    rows, spectra, trace, warmed = [], {}, {}, []
    for seed in cfg["test_seeds"]:
        with np.load(source/f"waveforms_{seed}.npz", allow_pickle=False) as saved:
            x = saved["x"]
        target = np.sqrt(peak)*x
        pairs = [
            tuple(x*z.item() for z in peak_drives),
            models["FIR"].predict(x),
            models["R4"].predict(x),
            models["R4"].predict_fixed(x,bits=18,frac=14,folded=True)[:2],
            models["FULL"].predict(x),
        ]
        for tag, drives in zip(tag_order, pairs):
            rf = pa.forward(*drives)
            y = rf["y"]
            if not np.all(rf["safe"]) or max(rf["pin1_w"].max(), rf["pin2_w"].max())>1+1e-10:
                raise ArithmeticError(f"Figure 8 method outside voltage or input domain: {tag}, seed {seed}")
            f,s = trace_psd(y)
            half = ACTIVE//2
            k = np.rint(f/(FS/FFT)).astype(int)
            pinband = np.sum(s[np.abs(k)<=half])
            left = np.sum(s[(k>= -3*half-1)&(k< -half)])
            right = np.sum(s[(k>half)&(k<=3*half+1)])
            lim = float(np.min(rf["vds_min_v"]))
            rows.append(dict(seed=seed,method=tag,**efficiency(y,rf["p_dc_w"],rf["p_in_w"],target),
                             acpr_left_dbc=10*np.log10(left/pinband), acpr_right_dbc=10*np.log10(right/pinband),
                             minimum_drain_v=lim))
            spectra.setdefault(tag,[]).append(s)
            trace[f"{tag}_{seed}"]=y
        trace[f"target_{seed}"]=target
        spectra.setdefault("target",[]).append(trace_psd(target)[1])
        # Slow-state closure, repeated record, thermal time constant much longer than the record.
        for key in ("balanced_R4", "R4"):
            d = SSMFModel.load(source/f"{key}.npz").predict_fixed(x,bits=18,frac=14,folded=True)[:2]
            cold = pa.forward(*d)
            h = np.array([np.mean(cold["p_diss1_w"]),np.mean(cold["p_diss2_w"])])
            for i in range(25):
                warm = OPA(h=h).forward(*d)
                diss = np.array([np.mean(warm["p_diss1_w"]),np.mean(warm["p_diss2_w"])])
                residual = float(np.max(np.abs(diss-h)))
                if residual < 1e-8:
                    break
                h = diss
            else:
                raise ArithmeticError("Slow-state closure did not converge")
            if not np.all(warm["safe"]):
                raise ArithmeticError("Slow-state closure reached a nonphysical PA sample")
            common = dict(seed=seed,method=key,record_samples=len(x),record_duration_us=1e6*len(x)/FS)
            for name, state, r, it, err in (("cold",np.zeros(2),cold,0,None),
                                            ("slow_equilibrium",h,warm,i+1,residual)):
                warmed.append(dict(**common,scenario=name, main_state_w=state[0], auxiliary_state_w=state[1],
                                   **efficiency(r["y"],r["p_dc_w"],r["p_in_w"],target),
                                   minimum_drain_v=float(np.min(r["vds_min_v"])),
                                   iterations=it, state_residual_w=err))
    aggregate = {}
    for tag, records in spectra.items():
        mag = np.mean(records,axis=0)
        norm = np.sum(mag[np.abs(k)<=half])*(FS/FFT)
        aggregate[tag] = 10*np.log10(np.maximum(mag/norm, 1e-30))
    export_csv(out/"data"/"rf_cold_linearization.csv",rows)
    export_csv(out/"data"/"rf_psd.csv",[
        dict(frequency_hz=float(hz),**{name:float(p[i]) for name,p in aggregate.items()})
        for i,hz in enumerate(f)
    ])
    np.savez_compressed(out/"data"/"rf_held_out_waveforms.npz",**trace)
    export_csv(out/"data"/"rf_thermal_slow_state.csv",warmed)
    return f,aggregate,trace,rows,warmed


def plot_linear(data, out, cfg):
    f,spec,trace,rows,_ = data
    fig = plt.figure(figsize=(7.16, 5.36))
    gs = fig.add_gridspec(2,2, left=.092, right=.977, top=.855, bottom=.10,
                         hspace=.57,wspace=.27,height_ratios=[1,1.27])
    a = fig.add_subplot(gs[0,0])
    b = fig.add_subplot(gs[0,1])
    c = fig.add_subplot(gs[1,:])
    styles = {
        "linear_equal_drive": ("Equal-drive baseline",GRAY,":","o"),
        "FIR_float": (r"$2\times2$ FIR",ORANGE,"--","s"),
        "R4_18_14": ("R4 fixed point",GREEN,"-","D"),
        "FULL_float": ("Full CM/DM",BLUE,"-.","^"),
    }
    legend = [Line2D([0],[0],color=co,ls=ls,label=label,marker=mk,ms=3.3)
              for label,co,ls,mk in styles.values()]
    fig.legend(handles=legend, loc="upper center", bbox_to_anchor=(.5,.968), ncols=4,
               frameon=False,columnspacing=2.05, handlelength=2.25, fontsize=8.1)
    seed = cfg["test_seeds"][0]
    target = trace[f"target_{seed}"]
    subset = slice(1,None,8)
    mag = np.abs(target)[subset]
    include = mag >= .1
    a.plot([0,4.35],[0,4.35],color="0.25",ls="--",lw=.7,label="Ideal")
    b.axhline(0,color="0.25",ls="--",lw=.7)
    for tag,(_,co,ls,mk) in styles.items():
        signal = trace[f"{tag}_{seed}"][subset]
        phi = np.angle(signal*target[subset].conj(),deg=True)
        a.scatter(mag,np.abs(signal),s=4.4,marker=mk,c=co,alpha=.40,linewidths=0)
        b.scatter(mag[include],phi[include],s=4.4,marker=mk,c=co,alpha=.40,linewidths=0)
        c.plot(f/1e6,spec[tag],color=co,ls=ls)
    c.plot(f/1e6,spec["target"],color=".24",ls=(0,(1,3.2)),lw=.76,label="Ideal OFDM")
    c.legend(frameon=True, edgecolor="none",loc="upper right",fontsize=7.5)
    xlabel=r"Target envelope $|s|$ ($\sqrt{\mathrm{W}}$)"
    a.set(xlabel=xlabel,ylabel=r"Output envelope $|y_{\mathrm{PA}}|$ ($\sqrt{\mathrm{W}}$)",
          xlim=(0,4.35),ylim=(0,4.72))
    b.set(xlabel=xlabel,ylabel="Phase error (deg)",xlim=(0,4.35))
    c.set(xlim=(-65,65),ylim=(-113,-68),xlabel="Frequency offset (MHz)",
          ylabel="PSD (dBc/Hz)")
    title(a,"(a)  AM/AM")
    title(b,"(b)  AM/PM")
    title(c,"(c)  Welch spectrum relative to in-band power")
    for ax in (a,b,c):
        grid(ax)
    edge=(ACTIVE//2+.5)*(FS/FFT)/1e6
    for x1,x2 in ((-3*edge,-edge),(edge,3*edge)):
        c.axvspan(x1,x2,color="#EEF2F7",zorder=0)
    save(fig,out/"figures"/"fig08_linearization")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source",type=Path,default=SOURCE)
    cli.add_argument("--out",type=Path,default=PAPER)
    args = cli.parse_args()
    source, out = args.source.resolve(),args.out.resolve()
    for folder in ("figures","data"):
        (out/folder).mkdir(parents=True,exist_ok=True)
    cfg = json_read(source/"run_manifest.json")
    if (cfg["sample_rate_hz"],cfg["fft"],cfg["active_tones"]) != (FS,FFT,ACTIVE):
        raise ValueError("The frozen waveform settings do not match the experiment constants")
    peak = cfg["peak_target_w"]
    configure()
    pa = OPA()
    curve_data = cv_family(pa,peak,cfg,out)
    plot_model(curve_data,out)
    anchors = plot_trajectory(pa,peak,out,source)
    print(f"8-W points: {[(x['point'],x['pdc_w']) for x in anchors]}",flush=True)
    records = linear_records(pa,cfg,out,source)
    plot_linear(records,out,cfg)
    print("Generated RF figures and records",flush=True)


if __name__=="__main__":
    main()
