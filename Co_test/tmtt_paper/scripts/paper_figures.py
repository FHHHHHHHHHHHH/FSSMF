"""Author editable vector diagrams and plot the six-transmitter SWIPT experiment."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.ticker import MaxNLocator
import numpy as np


HERE = Path(__file__).resolve().parents[1]
DATA, FIGS = HERE/"data", HERE/"figures"
try:
    findfont("Times New Roman", fallback_to_default=False)
    font = "Times New Roman"
except ValueError:
    font = "STIXGeneral"
mpl.rcParams.update({"font.family":"serif", "font.serif":[font], "mathtext.fontset":"stix",
                    "font.size":8.5, "pdf.fonttype":42, "axes.linewidth":.65,
                    "xtick.direction":"in","ytick.direction":"in","savefig.facecolor":"white"})

NAVY, BLUE, GRAY, TEAL = "#25354b", "#326891", "#d9e1e8", "#186d60"


def box(ax,x,y,w,h,label,tint="#f5f7fa",size=8.5):
    ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle="round,pad=0.03,rounding_size=0.12",
                                facecolor=tint,edgecolor=NAVY,linewidth=.62,zorder=3))
    ax.text(x,y,label,ha="center",va="center",fontsize=size,color="#182735",zorder=4)
    return (x-w/2,y),(x+w/2,y)


def wire(ax,a,b,*,pattern="solid",color=NAVY):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=8,shrinkA=2,shrinkB=1.5,
                                 linewidth=.75,linestyle=pattern,color=color,zorder=2))


def chain(ax,blocks):
    for left,right in zip(blocks,blocks[1:]):
        wire(ax,left[1],right[0])


def save(fig,name):
    FIGS.mkdir(exist_ok=True,parents=True)
    fig.savefig(FIGS/(name+".pdf"))
    fig.savefig(FIGS/(name+".png"),dpi=450)
    plt.close(fig)


def architecture():
    fig,axes=plt.subplots(2,1,figsize=(7.16,3.3))
    for ax in axes:
        ax.set(xlim=(0,13),ylim=(0,4.15))
        ax.axis("off")
    for ax, proposed in zip(axes,(False,True)):
        ax.text(.12,3.88,"(b)  Asymmetric outphasing with shared-state DPD" if proposed else
                "(a)  Single-branch companding and DPD",va="top",fontweight="bold",color=NAVY,fontsize=9)
        y=2.55
        source=box(ax,.68,y,1.12,.87,"OFDM")
        if proposed:
            scs=box(ax,2.02,y,1.12,.87,"SCS")
            dpd=box(ax,3.52,y,1.51,.87,r"$\mathcal{F}_{\rm SSMF}$","#e8f3f1")
            pa=box(ax,5.41,y,1.67,.87,"Asymmetric\nAB/C OPA","#e8f3f1")
            chain(ax,[source,scs,dpd])
            for dy in (-.15,.15):
                wire(ax,(dpd[1][0],y+dy),(pa[0][0],y+dy),color=TEAL)
            ax.text(4.47,1.76,"Two RF drives",color=TEAL,ha="center",fontsize=7.8)
        else:
            comp=box(ax,2.02,y,1.12,.87,r"$\mu$-law")
            dpd=box(ax,3.52,y,1.51,.87,"1-D DPD")
            pa=box(ax,5.41,y,1.67,.87,"Single-branch\nPA")
            chain(ax,[source,comp,dpd,pa])
        link=box(ax,7.04,y,1.04,.87,"Channel")
        split=box(ax,8.58,y,1.32,.87,"Power\nsplitter")
        chain(ax,[pa,link,split])
        rx=box(ax,10.34,y,1.49,.87,"AGC" if proposed else "AGC and\nexpander",
               "#e8f3f1" if proposed else "#f5f7fa")
        info=box(ax,12.16,y,1.42,.87,"OFDM\nreceiver")
        eh=box(ax,10.34,.67,1.49,.87,"Rectifier","#fff5e9")
        load=box(ax,12.16,.67,1.42,.87,"DC load","#fff5e9")
        chain(ax,[split,rx,info]); chain(ax,[eh,load])
        ax.plot([8.58,8.58],[2.10,.67],color=NAVY,linewidth=.75)
        wire(ax,(8.58,.67),eh[0])
        ax.text(9.34,3.13,r"$1-\rho$",ha="center",fontsize=8)
        ax.text(9.10,.94,r"$\rho$",ha="center",fontsize=8)
    fig.subplots_adjust(left=.026,right=.985,top=.985,bottom=.033,hspace=.13)
    save(fig,"fig01_swipt_architecture")


def operator():
    fig,ax=plt.subplots(figsize=(7.16,2.85))
    ax.axis("off")
    ax.set(xlim=(0,13),ylim=(0,5.9))
    y=4.00
    x=box(ax,.66,y,1.16,.89,r"$x[n]$")
    ce=box(ax,2.03,y,1.32,.95,"SCS\n"+r"$u_1,u_2$")
    butterfly=box(ax,3.93,y,1.60,.95,"Butterfly\n"+r"$c,d$")
    lanes=box(ax,6.19,y,1.45,.95,"Modal taps\n"+r"$c_m,d_m$")
    horner=box(ax,8.68,y,2.36,1.04,"Horner gains +\ncross-mode terms","#e8f3f1")
    combine=box(ax,11.50,y,2.05,.95,"Inverse butterfly\n"+r"$w_1,w_2$")
    chain(ax,[x,ce,butterfly,lanes,horner,combine])
    q=box(ax,3.93,1.55,1.97,1.02,"One state\n"+r"$q=4|c|^2$","#e8f3f1")
    hist=box(ax,6.19,1.55,1.71,1.02,"Shared state taps\n"+r"$q_m$")
    coeff=box(ax,8.68,1.55,2.29,1.02,"Mode-indexed\ncoefficient banks")
    wire(ax,(3.93,3.49),(3.93,2.10),color=TEAL)
    wire(ax,q[1],hist[0],color=TEAL)
    ax.plot([6.19,6.19,7.84],[2.105,2.69,2.69],color=TEAL,linewidth=.75,zorder=1)
    wire(ax,(7.84,2.69),(7.84,3.45),color=TEAL)
    wire(ax,(9.34,2.09),(9.34,3.45))
    ax.text(.12,5.52,"Constant-envelope\ncommand coordinates",ha="left",va="top",color=BLUE)
    ax.text(10.4,5.52,"Variable-amplitude and\nphase PA drives",ha="left",va="top",color=BLUE)
    ax.text(3.93,.46,r"$q_d=1-q$ on the SCS manifold",ha="center",color=TEAL,fontsize=9)
    ax.text(9.25,.46,"One engine alternates CM and DM in the folded core",ha="center",color=TEAL,fontsize=9)
    fig.subplots_adjust(left=.025,right=.995,top=.985,bottom=.026)
    save(fig,"fig04_shared_state_operator")


def results():
    def rows(name):
        with (DATA/(name+".csv")).open(encoding="utf-8-sig",newline="") as stream:
            return list(csv.DictReader(stream))
    sweep=rows("fernandez_system_summary")
    split=rows("fernandez_system_split")
    methods=("sspa_ofdm","sspa_dpd","sspa_mu_dpd","opa_linear","opa_equal_r4","opa_mixed_r4")
    labels=("SSPA, OFDM","SSPA, 1-D DPD",r"SSPA, $\mu$-law + DPD","OPA, fixed map","OPA, equal R4","OPA, mixed R4")
    colors=["#41464c","#326891","#a55a24","#677b32","#6f4785","#137365"]
    fig,axes=plt.subplots(2,2,figsize=(7.16,5.0))
    a,b,c,d=axes.flat
    markers=("o","s","^","v","D","P")
    styles=("-",":","--","-.",(0,(6,2,1,2)),(0,(2.8,1.3,1.4,1.3)))
    for i,name in enumerate(methods):
        rs=sorted((r for r in sweep if r["method"]==name),key=lambda r:float(r["target_tx_w"]))
        for ax,key,scale in ((a,"noiseless_evm_pct",1.),(b,"rx_dc_w",1e6),(c,"pa_efficiency_pct",1.)):
            if ax is c and i<3:
                continue
            ax.plot([float(r["target_tx_w"]) for r in rs],
                    [scale*float(r[key]) for r in rs],marker=markers[i],linestyle=styles[i],
                    color=colors[i],lw=1.05,markersize=3.7,markerfacecolor="white",
                    markeredgewidth=.76,label=labels[i])
        rs=sorted((r for r in split if r["method"]==name and float(r["target_tx_w"])==2.),
                  key=lambda r:float(r["rho"]))
        d.plot([1e6*float(r["rx_dc_w"]) for r in rs],[float(r["sinr_db"]) for r in rs],
               marker=markers[i],linestyle=styles[i],color=colors[i],lw=1.05,markersize=3.7,
               markeredgewidth=.76,markerfacecolor="white",markevery=(i%2,2))
    r0=sorted((r for r in sweep if r["method"]=="sspa_ofdm"),key=lambda r:float(r["target_tx_w"]))
    c.plot([float(r["target_tx_w"]) for r in r0],[float(r["pa_efficiency_pct"]) for r in r0],
           ls=(0,(4,2)),lw=1.05,color="0.25")
    c.text(.49,.23,"SSPA fixed-current Class-A convention",ha="center",va="center",transform=c.transAxes,
           fontsize=7.4,bbox={"facecolor":"white","pad":1.4,"edgecolor":"none"})
    a.axhline(8.,ls=(0,(3,2)),color=".55",lw=.8)
    a.text(.02,8.3,"EVM limit",ha="left",va="bottom",transform=a.get_yaxis_transform(),color=".35",fontsize=7.5)
    a.set(ylabel="Subcarrier EVM (%)",yscale="log")
    b.set(ylabel=r"Harvested DC ($\mu$W)")
    c.set(ylabel="Modeled drain efficiency (%)",ylim=(0,60))
    d.set(xlabel=r"Harvested DC ($\mu$W)",ylabel="Effective SINR (dB)")
    titles=("(a) Data-subcarrier fidelity",r"(b) Harvested power at $\rho=0.5$",
            "(c) PA efficiency under stated DC models","(d) Power splitting at 2 W")
    for ax,title in zip(axes.flat,titles):
        ax.set_title(title,loc="left",fontsize=8.9,pad=5)
        if ax is not a:
            ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.grid(axis="y",color="0.90",linewidth=.5)
        ax.set_axisbelow(True)
        if ax is not d:
            ax.set_xlabel("Matched mean RF output (W)")
            ax.set_xticks([.4,.8,1.2,1.6,2.,2.4])
    fig.legend(*a.get_legend_handles_labels(),loc="upper center",bbox_to_anchor=(.52,.992),
               frameon=False,ncol=3,fontsize=7.6,columnspacing=1.4,handlelength=2.5)
    fig.subplots_adjust(left=.092,right=.986,bottom=.092,top=.855,wspace=.34,hspace=.49)
    save(fig,"fig09_swipt_tradeoff")


if __name__=="__main__":
    architecture()
    operator()
    results()
