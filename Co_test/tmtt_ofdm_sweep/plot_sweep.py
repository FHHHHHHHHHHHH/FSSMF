"""Draw a common OFDM or PA-port input sweep in IEEE two-column dimensions."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np


HERE = Path(__file__).resolve().parent
# The four line types and marker shapes retain their meaning in monochrome.
STYLES = {
    "balanced_direct": ("Equal-amplitude reference", "#242424", "-", "o"),
    "mixed_direct": ("Mixed-mode reference", "#aa4319", (0, (5.7, 2.5)), "^"),
    "balanced_r4": ("Equal-amplitude F-SSMF", "#24638c", (0, (1.4, 2.0)), "s"),
    "mixed_r4": ("Mixed-mode F-SSMF", "#754878", (0, (6.0, 2.3, 1.4, 2.3)), "D"),
}
PANELS = (("pout_w", "(a)  Mean combined RF output power (W)"),
          ("de_pct", "(b)  Drain efficiency (%)"),
          ("pae_pct", "(c)  Power-added efficiency (%)"),
          ("pdc_w", "(d)  Mean drain DC power (W)"))


def read_sweep(source, rf_input=False):
    series = {method: {} for method in STYLES}
    control = "rf_input_dbm" if rf_input else "bb_input_dbfs"
    with Path(source).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = {control, "method", "n_records", "n_samples", "pin_w"} | {key for key, _ in PANELS}
        missing = fields.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"Missing plot columns: {sorted(missing)}")
        for line, record in enumerate(reader, 2):
            method = record["method"]
            if method not in STYLES:
                raise ValueError(f"Unknown method {method!r} on line {line}")
            level = float(record[control])
            if not np.isfinite(level) or level in series[method]:
                raise ValueError(f"Invalid or duplicate input level on line {line}")
            row = {key: float(record[key]) for key, _ in PANELS}
            pin, pout, pdc = float(record["pin_w"]), row["pout_w"], row["pdc_w"]
            if not np.isfinite([pin, *row.values()]).all() or min(pin, pout) < 0 or pdc <= 0:
                raise ValueError(f"Invalid power or efficiency on line {line}")
            de, pae = 100*pout/pdc, 100*(pout-pin)/pdc
            if not np.allclose([row["de_pct"], row["pae_pct"]], [de, pae], atol=.005, rtol=5e-5):
                raise ValueError(f"Efficiency disagrees with pooled power totals on line {line}")
            counts = int(record["n_records"]), int(record["n_samples"])
            if min(counts) < 1 or counts[1] < counts[0]:
                raise ValueError(f"Invalid record or sample counts on line {line}")
            series[method][level] = dict(row, counts=counts)
    levels = sorted(series["balanced_direct"])
    if len(levels) < 2 or any(sorted(table) != levels for table in series.values()):
        raise ValueError(f"All four methods must contain the same {control} levels")
    for level in levels:
        if len({table[level]["counts"] for table in series.values()}) != 1:
            raise ValueError(f"Methods have different record or sample counts at {control}={level}")
    return np.array(levels), series


def draw(csv_path, output_directory, *, rf_input=False):
    """Return paths of the vector PDF and 600-dpi PNG generated from pooled sweep rows."""
    levels, series = read_sweep(csv_path, rf_input=rf_input)
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    try:
        font_manager.findfont("Times New Roman", fallback_to_default=False)
        family = "Times New Roman"
    except ValueError:
        family = "STIXGeneral"
    settings = {
        "font.family": "serif", "font.serif": [family], "font.size": 9,
        "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": .60, "axes.labelsize": 9,
        "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "axes.unicode_minus": True,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.major.width": .6,
        "ytick.major.width": .6, "xtick.major.size": 3, "ytick.major.size": 3,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    }
    handles = []
    # Legend reads by column: equal-amplitude methods on the left and mixed-mode on the right.
    for method in ("balanced_direct", "balanced_r4", "mixed_direct", "mixed_r4"):
        label, color, style, marker = STYLES[method]
        handles.append(Line2D([], [], label=label, color=color, linestyle=style, linewidth=1.05,
                              marker=marker, markersize=4.3, markeredgewidth=.9, markerfacecolor="white"))
    basename = "tmtt_rf_input_power" if rf_input else "tmtt_ofdm_power"
    xlabel = "Mean total PA RF input power (dBm)" if rf_input else "Mean OFDM input power (dBFS)"
    pdf, png = output/f"{basename}.pdf", output/f"{basename}.png"
    show_output_dbm = all(row["pout_w"] > 0 for table in series.values() for row in table.values())
    with plt.rc_context(settings):
        fig, axes = plt.subplots(2, 2, sharex=True, figsize=(7.16, 4.65))
        try:
            fig.subplots_adjust(left=.087, right=.982, bottom=.119, top=.841, wspace=.22, hspace=.34)
            fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.53, .986),
                       ncol=2, frameon=False, fontsize=8.7, handlelength=3.4, handletextpad=.65,
                       columnspacing=2.4, labelspacing=.29, borderaxespad=0)
            # Spread markers over the measured levels so near-coincident curves remain visible.
            # All coordinates retain their original x and y values.
            interval = max(4, 4*int(np.ceil(len(levels)/32)))
            for axis, (key, title) in zip(axes.flat, PANELS):
                ys = []
                for index, (method, (_, color, style, marker)) in enumerate(STYLES.items()):
                    y = np.array([series[method][x][key] for x in levels])
                    if key == "pout_w" and show_output_dbm:
                        # Convert the pooled mean in watts, not individual dBm observations.
                        y = 10*np.log10(1000*y)
                    ys.append(y)
                    axis.plot(levels, y, color=color, linestyle=style, linewidth=1.05,
                              solid_capstyle="round", dash_capstyle="round", zorder=2)
                    offset = (index*interval)//4
                    idx = np.arange(offset, len(levels), interval)
                    if idx.size == 0:
                        idx = [index % len(levels)]
                    axis.plot(levels[idx], y[idx], linestyle="none", marker=marker, color=color,
                              markersize=4.4, markeredgewidth=.9, markerfacecolor="white", zorder=4)
                if key == "pout_w" and show_output_dbm:
                    title = title.replace("(W)", "(dBm)")
                axis.set_title(title, loc="left", fontweight="normal", fontsize=9.6, pad=4.5)
                axis.grid(axis="y", color="0.88", linewidth=.48, zorder=0)
                axis.set_axisbelow(True)
                axis.tick_params(pad=3, top=True, right=True)
                axis.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10]))
                axis.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
                lo, hi = np.min(ys), np.max(ys)
                pad = max((hi-lo)*.10, abs((hi+lo)/2)*.008, 1e-5)
                clip_zero = lo >= 0 and (key != "pout_w" or not show_output_dbm)
                bottom = max(0., lo-pad) if clip_zero else lo-pad
                axis.set_ylim(bottom, hi+pad)
            # Use evenly spaced, round axis labels for dense sweeps including irregular endpoints.
            if len(levels) <= 7:
                ticks = levels
            else:
                ticks = MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]).tick_values(levels[0], levels[-1])
                ticks = ticks[(ticks >= levels[0]) & (ticks <= levels[-1])]
                if len(ticks) >= 2 and levels[-1]-ticks[-1] >= .75*(ticks[-1]-ticks[-2]):
                    ticks = np.append(ticks, levels[-1])
            axes[1,0].set_xticks(ticks)
            margin = .035*(levels[-1]-levels[0])
            axes[1,0].set_xlim(levels[0]-margin, levels[-1]+margin)
            fig.supxlabel(xlabel, x=.535, y=.031, fontsize=9.5)
            fig.savefig(pdf, format="pdf", metadata={"Title":f"OPA response versus {xlabel}"})
            fig.savefig(png, dpi=600, format="png")
        finally:
            plt.close(fig)
    return pdf, png


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="Override the pooled CSV for the selected input plane")
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--rf-input", action="store_true", help="Use the RF input reference plane in dBm")
    args = parser.parse_args()
    source = args.csv or HERE/("rf_input_plot_data.csv" if args.rf_input else "plot_data.csv")
    for path in draw(source, args.out, rf_input=args.rf_input):
        print(path.resolve())
