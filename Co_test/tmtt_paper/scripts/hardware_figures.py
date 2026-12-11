"""Audit routed FPGA artifacts and export T-MTT figures 6, 7 and 10."""

import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, patches
import numpy as np

PAPER = Path(__file__).resolve().parents[1]
CO_TEST = PAPER.parent
sys.path.insert(0, str(CO_TEST))

from hardware_evidence import ARCHIVE, audit, cell, power_fields, read_text


DATA = PAPER / "data"
FIG = PAPER / "figures"
COLORS = {"B": "#21577d", "C": "#963c2c", "gray": "#4c5157", "light": "#ebeff2"}
RATES = ("low", "mid", "high")
RATE_LABELS = {"low": "1", "mid": "368.64", "high": "737.28"}
COMPONENTS = {"clock_w": "Clocks", "clb_w": "CLB Logic", "signals_w": "Signals", "dsp_w": "DSPs"}
CLOCK_CONTROL = "mid_same_clock"
ACTIVITY_ORDER = [
    ("low", "B"), ("low", "C"), ("mid", "B"), ("mid", "C"), (CLOCK_CONTROL, "C"), ("high", "B"), ("high", "C"),
]


def write_csv(name, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (DATA/name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def split_power(report):
    start = report.rfind("1.1 On-Chip Components")
    stop = report.find("1.2 Power Supply Summary", start)
    return {key: float(cell(report[start:stop], label)) for key, label in COMPONENTS.items()}


def load_evidence():
    historic = audit(ARCHIVE)
    endpoint_json = CO_TEST/"results"/"hardware_current.json"
    midpoint_json = DATA/"hardware_mid"/"summary.json"
    equal_clock_json = DATA/"hardware_mid_equal_clock"/"summary.json"
    endpoint = json.loads(endpoint_json.read_text(encoding="utf-8"))
    midpoint = json.loads(midpoint_json.read_text(encoding="utf-8"))
    equal_clock = json.loads(equal_clock_json.read_text(encoding="utf-8"))
    for replay in (midpoint, equal_clock):
        for key in ("model_sha256", "input_sha256"):
            if endpoint[key] != replay[key]:
                raise ValueError(f"Invalid comparison: endpoint/midpoint {key}")
        if replay["packed_input_sha256"]["config.hex"] != endpoint["config_sha256"]:
            raise ValueError("Mismatched coefficients")
    original_words = CO_TEST/"results"/"hardware_current"/"inputs"/"expected.hex"
    groups, activity, vectorless = historic["abcd"], [], []
    for src, parent, tag in ((endpoint, CO_TEST/"results", "endpoint"),
                             (midpoint, DATA, "midpoint"), (equal_clock, DATA, "midpoint_equal_clock")):
        for row in src["records"]:
            report_dir = parent/row["reports"]
            p = report_dir/"power_saif.rpt"
            text = p.read_text(encoding="utf-8")
            result = power_fields(text)
            if any(row[k] != result[k] for k in result):
                raise ValueError(f"Power report and summary differ: {p}")
            if (report_dir/"rtl_output.hex").read_text().lower().splitlines() != original_words.read_text().splitlines():
                raise ValueError(f"Output word does not match: {report_dir}")
            with gzip.open(report_dir/"activity.saif.gz", "rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            if digest != row["saif_sha256"]:
                raise ValueError("SAIF hash mismatch")
            detail = split_power(text)
            if abs(sum(detail.values())-row["dynamic_w"]) > .0021:
                raise ValueError("Dynamic breakdown exceeds Vivado rounding tolerance")
            activity.append(dict(origin=tag, estimate="RTL SAIF on routed OOC", **row,
                                 **detail, power_report=p.as_posix()))
    activity.sort(key=lambda r: ACTIVITY_ORDER.index((r["profile"], r["architecture"])))
    if [(r["profile"], r["architecture"]) for r in activity] != ACTIVITY_ORDER:
        raise ValueError("Missing comparison groups")
    for r in activity:
        effective = 4*r["clock_mhz"]*1e6/r["accepted_beat_every_cycles"]
        if not math.isclose(effective, r["sample_rate_hz"], rel_tol=1e-7):
            raise ValueError("Clock and input spacing disagree")
        reference = "mid" if r["profile"] == CLOCK_CONTROL else r["profile"]
        b = activity[ACTIVITY_ORDER.index((reference, "B"))]
        if not math.isclose(b["sample_rate_hz"], r["sample_rate_hz"], rel_tol=1e-7):
            raise ValueError("Unmatched effective throughput")
        if r["profile"] == CLOCK_CONTROL and r["clock_mhz"] != b["clock_mhz"]:
            raise ValueError("Unmatched midpoint control clock")
    with ZipFile(ARCHIVE) as archive:
        for group in groups:
            member = group["raw_report_dir"]+"/power_estimate.rpt"
            text = read_text(archive, member)
            vectorless.append(dict(origin="historical", estimate="vectorless routed OOC",
                                   architecture=group["architecture"], profile="high",
                                   clock_mhz=group["clock_mhz"], sample_rate_hz=group["sample_rate_hz"],
                                   accepted_beat_every_cycles=group["ii_cycles"],
                                   dynamic_w=group["vectorless_dynamic_w"],
                                   static_w=float(cell(text,"Device Static (W)")),
                                   total_on_chip_w=float(cell(text,"Total On-Chip Power (W)")),
                                   confidence=cell(text,"Confidence Level"),
                                   **split_power(text), power_report=ARCHIVE.as_posix()+"!"+member))
    return groups, activity, vectorless


def supply_rows(activity):
    with (CO_TEST/"results"/"energy_current.csv").open(encoding="utf-8-sig", newline="") as stream:
        existing = list(csv.DictReader(stream))
    invariant_keys = ("seed", "first_sample", "samples", "pa_dc_w", "driver_dc_w", "rx_dc_w",
                      "base_rx_dc_w", "base_pa_dc_w", "base_driver_dc_w")
    ref = {key: float(existing[0][key]) for key in invariant_keys}
    for row in existing:
        if any(not math.isclose(float(row[k]), ref[k], rel_tol=1e-9) for k in invariant_keys):
            raise ValueError("Energy rows use different RF operating points")
    if not math.isclose(ref["rx_dc_w"], ref["base_rx_dc_w"], rel_tol=1e-7):
        raise ValueError("Reference and R4 use different received load powers")
    ans = []
    base = ref["base_pa_dc_w"] + ref["base_driver_dc_w"]
    pa = ref["pa_dc_w"] + ref["driver_dc_w"]
    for common in (0., 1., 2., 5.):
        for row in activity:
            eta0 = ref["base_rx_dc_w"] / (base+common)
            source = pa + row["dynamic_w"] + common
            ans.append(dict(profile=row["profile"], architecture=row["architecture"],
                            rate_msps=row["sample_rate_hz"]/1e6, **ref, common_w=common,
                            dpd_dynamic_w=row["dynamic_w"], modeled_supply_w=source,
                            reference_supply_w=base+common, breakeven_core_w=base-pa,
                            eta_w_per_w=ref["rx_dc_w"]/source, reference_eta_w_per_w=eta0,
                            saving_pct=100*(1-source/(base+common))))
    return ans


def configure():
    for font in ("Times New Roman", "STIXGeneral"):
        try:
            font_manager.findfont(font, fallback_to_default=False)
            break
        except ValueError:
            pass
    plt.rcParams.update({
        "font.family": font, "font.size": 9, "mathtext.fontset": "stix",
        "axes.linewidth": .60, "xtick.direction": "in", "ytick.direction": "in",
        "axes.unicode_minus": True, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white",
    })


def export(fig, stem):
    fig.savefig(FIG/f"{stem}.pdf", metadata={"Title": stem.replace("_"," ")})
    fig.savefig(FIG/f"{stem}.png", dpi=600)
    plt.close(fig)


def rtl_diagram():
    fig, ax = plt.subplots(figsize=(7.16, 3.28))
    fig.subplots_adjust(.025,.035,.975,.98)
    ax.set(xlim=(0,1), ylim=(0,1))
    ax.axis("off")

    def box(x, y, w, h, value, fill="white", size=9):
        ax.add_patch(patches.Rectangle((x,y),w,h,edgecolor="#344858",facecolor=fill,linewidth=.7))
        ax.text(x+w/2,y+h/2,value,ha="center",va="center",fontsize=size,linespacing=1.15)

    def arrow(x1,y1,x2,y2):
        ax.annotate("", (x2,y2), (x1,y1),
                    arrowprops=dict(arrowstyle="-|>", color="#344858", lw=.75, shrinkA=1, shrinkB=1))

    ax.text(.012,.951,"(a)  Folded streaming datapath",fontsize=10)
    y, h = .56, .185
    box(.012,y,.13,h,"Two Q1.15\ninput streams\n$L=4$ samples")
    box(.173,y,.166,h,"Butterflies, $q_c$\nand tap history\n20 DSP", "#e9f0f5")
    box(.371,y,.147,h,"Hold and select\nCM / DM\noperands")
    box(.550,y,.209,h,"4 modal engines\nHorner main + cross\n$4\\times52$ DSP", "#e9f0f5")
    box(.790,y,.197,h,"Pair modal outputs\n$w_{1,2}=z_c\\pm z_d$\nTwo Q1.15 streams")
    for l, r in ((.142,.173),(.339,.371),(.518,.550),(.759,.790)):
        arrow(l,y+h/2,r,y+h/2)
    box(.550,.807,.209,.107,"Tagged coefficient bank\nmode selects addresses", "#eff0ef",8.7)
    arrow(.655,.807,.655,y+h)
    ax.text(.012,.495,"All arithmetic uses one 368.64 MHz clock. At full rate, one four-sample beat is accepted every two clocks.",
            fontsize=8.7, va="center")
    ax.text(.012,.365,"(b)  Modal issues after the state pipeline",fontsize=10)
    ax.text(.018,.198,"Engine issue",va="center",fontsize=9)
    for j, label in enumerate(("CM beat $m$", "DM beat $m$", "CM beat $m+1$", "DM beat $m+1$")):
        x = .177+.194*j
        ax.text(x+.092,.294,("$k$" if not j else f"$k+{j}$"),ha="center",va="center",fontsize=8.9)
        box(x,.139,.183,.111,label,("#e9f0f5" if not j%2 else "#f6ede7"),8.7)
    ax.text(.018,.052,"Four engines are reused in adjacent slots. Only accepted beats advance the signal history.",fontsize=8.7)
    export(fig,"fig06_streaming_rtl")


def ablation_figure(groups, activity):
    fig = plt.figure(figsize=(7.16,3.48))
    gs = fig.add_gridspec(2,2,width_ratios=(.83,1.22), hspace=.37,wspace=.30)
    d = fig.add_subplot(gs[0,0])
    area = fig.add_subplot(gs[1,0],sharex=d)
    p = fig.add_subplot(gs[:,1])
    fig.subplots_adjust(.09,.15,.98,.86)
    group_order = "ABCD"
    a = {r["architecture"]:r for r in groups}
    states = np.array([a[j]["state_dsp"] for j in group_order])
    engines = np.array([a[j]["mode_dsp"] for j in group_order])
    x = np.arange(len(group_order))
    d.bar(x,states,width=.62,color="#95aebc",edgecolor="#344858",linewidth=.55,label="State front end")
    d.bar(x,engines,bottom=states,width=.62,color="#3d657a",edgecolor="#344858",
          linewidth=.55,label="Modal engines",hatch="//")
    for i, v in enumerate(states+engines):
        d.text(i,v+13,f"{v}",ha="center",va="bottom",fontsize=8)
    d.set(ylabel="DSP48E2 (count)", ylim=(0,510), yticks=[0,200,400])
    d.set_title("(a)  Routed resource ablation",loc="left",fontsize=10)
    d.legend(ncol=2,fontsize=7.7,frameon=False,loc="lower center",bbox_to_anchor=(.5,1.14),
             handlelength=1.2,columnspacing=.9)
    d.tick_params(labelbottom=False)
    area.bar(x-.17,[a[j]["lut"]/1000 for j in group_order],.32,color="#8aa8bd",edgecolor="#344858",
             linewidth=.5,label="LUT")
    area.bar(x+.17,[a[j]["ff"]/1000 for j in group_order],.32,color="#f0d0ac",edgecolor="#344858",
             linewidth=.5,label="FF",hatch="..")
    area.set(xticks=x,xticklabels=list(group_order),ylabel="LUT/FF ($\\times 10^3$)", ylim=(0,17.7),yticks=[0,5,10,15])
    area.legend(ncol=2,fontsize=7.8,frameon=False,loc="upper center",borderpad=0,columnspacing=1.2)

    pos = np.array([0,.78,2.20,2.98,3.76,5.18,5.96])
    colors = ["#dbd4c5","#e5b996","#8aa8bd","#3d657a"]
    names = ["Clock","CLB","Signals","DSP"]
    bases = np.zeros(len(pos))
    for color, label, key, hatch in zip(colors,names,COMPONENTS,("..","\\\\","//","")):
        part = [r[key] for r in activity]
        p.bar(pos,part,.60,bottom=bases,color=color,edgecolor="#344858",linewidth=.55,
              label=label,hatch=hatch)
        bases += np.array(part)
    for i,r in enumerate(activity):
        p.text(pos[i],bases[i]+.027,f"{r['dynamic_w']:.3f}",va="bottom",ha="center",fontsize=8.1)
    p.set(xticks=pos,xticklabels=["C$^*$" if r["profile"]==CLOCK_CONTROL else r["architecture"] for r in activity],
          ylabel="Estimated dynamic power (W)",ylim=(0,1.85),yticks=[0,.4,.8,1.2,1.6])
    for middle, rate in zip((.39,2.98,5.57), RATES):
        p.text(middle,-.111,RATE_LABELS[rate],transform=p.get_xaxis_transform(),ha="center",va="top",fontsize=8.5)
    p.text(.5,-.175,"Effective throughput (MS/s)",transform=p.transAxes,ha="center",va="top")
    p.set_title("(b)  Routed power with RTL activity",loc="left",fontsize=10)
    p.legend(ncol=4,frameon=False,fontsize=8.1,loc="lower center",bbox_to_anchor=(.5,1.07),
             handlelength=1.20,columnspacing=1.0)
    for axis in (d,area,p):
        axis.set_axisbelow(True)
        axis.grid(axis="y",alpha=.32,lw=.45)
    export(fig,"fig07_hardware_ablation")


def supply_figure(rows):
    rows = [r for r in rows if r["common_w"]==0.]
    fig, (p,e) = plt.subplots(1,2,figsize=(7.16,2.95))
    fig.subplots_adjust(.094,.18,.98,.79,wspace=.39)
    x = np.arange(3)
    for placement, arch, hatch in ((x+[-.13,-.25,-.13],"B",""),(x+[.13,0.,.13],"C","//")):
        sub = [r for r in rows if r["architecture"]==arch and r["profile"]!=CLOCK_CONTROL]
        spec = dict(color=COLORS[arch],edgecolor=COLORS[arch],linewidth=.8,hatch=hatch)
        p.bar(placement,[r["modeled_supply_w"] for r in sub],.22,label=arch,**spec)
        e.plot(placement,[1e6*r["eta_w_per_w"] for r in sub],ls="none",
               marker=("o" if arch=="B" else "s"),ms=6,mfc="white",mec=COLORS[arch],
               label=arch)
    control = next(r for r in rows if r["profile"]==CLOCK_CONTROL)
    p.bar(1.25,control["modeled_supply_w"],.22,facecolor="white",edgecolor=COLORS["C"],linewidth=.9,
          hatch="...",label="C* at 184.32 MHz")
    e.plot(1.25,1e6*control["eta_w_per_w"],marker="^",ms=6,mfc="white",mec=COLORS["C"])
    baseline_label = "Equal-amplitude reference"
    p.axhline(rows[0]["reference_supply_w"],color="#383838",lw=.9,ls="--",label=baseline_label)
    e.axhline(1e6*rows[0]["reference_eta_w_per_w"],color="#383838",lw=.9,ls="--",label=baseline_label)
    p.set(ylabel="Modeled source power (W)",ylim=(0,8.2),yticks=[0,2,4,6,8])
    e.set(ylabel="Load DC / modeled supply ($\\mu$W/W)",ylim=(14,20),yticks=[14,16,18,20])
    p.set_title("(a)  Supply for the same received DC",fontsize=10,loc="left")
    e.set_title("(b)  DC-to-DC efficiency proxy",fontsize=10,loc="left")
    handles, labels = p.get_legend_handles_labels()
    by_label = dict(zip(labels,handles))
    order = ("B","C","C* at 184.32 MHz",baseline_label)
    fig.legend([by_label[x] for x in order],order,loc="upper center",bbox_to_anchor=(.53,.979),
               ncol=4,frameon=False,handlelength=1.7,columnspacing=1.5,fontsize=8.7)
    for ax in (p,e):
        ax.set(xticks=x,xticklabels=[RATE_LABELS[q] for q in RATES],xlim=(-.45,2.45),
               xlabel="Effective throughput (MS/s)")
        ax.set_axisbelow(True)
        ax.grid(axis="y",alpha=.32,lw=.45)
    export(fig,"fig10_supply_efficiency")


def main():
    DATA.mkdir(parents=True,exist_ok=True)
    FIG.mkdir(parents=True,exist_ok=True)
    groups, activity, vectorless = load_evidence()
    supply = supply_rows(activity)
    write_csv("hardware_resources.csv",groups)
    write_csv("hardware_power.csv",vectorless+activity)
    write_csv("hardware_supply.csv",supply)
    configure()
    rtl_diagram()
    ablation_figure(groups,activity)
    supply_figure(supply)
    print(f"Wrote {len(groups)} routed resource records, {len(vectorless)+len(activity)} power records, "
          f"and {len(supply)} supply sensitivity cases.")


if __name__ == "__main__":
    main()
