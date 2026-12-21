#!/usr/bin/env python
"""Radius of gyration (Rg) vs time for all variants + WT, superimposed.

Makes a combined figure (apo, holo, TRIS). Legend order: descending system
size (100 -> 50). Output: PNG + SVG.
"""
import argparse
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "figure-data")
OUTDIR = os.path.join(HERE, "..", "figures")
os.makedirs(OUTDIR, exist_ok=True)
RG = os.path.join(DATA, "rg")

VARIANTS = [
    ("100_1aqm", "100_WT", "#1f77b4"),
    ("90_seqchop", "90_Seqchop", "#ff7f0e"),
    ("80_seqchop", "80_Seqchop", "#2ca02c"),
    ("70_shellchopesm", "70_Shellchop", "#d62728"),
    ("60_shellchopesm", "60_Shellchop", "#9467bd"),
    ("50_bagel", "50_Bagel", "#8c564b"),
]
CONDITIONS = [("apo", "Apo"), ("holo", "Holo"), ("trs", "TRIS")]


def read_xvg(path):
    x, y = [], []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line[0] in "#@&":
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            x.append(float(parts[0]))
            y.append(float(parts[1]))  # total Rg (nm)
    # gmx gyrate (this GROMACS build) writes time in ps; convert to ns
    if x and max(x) > 1000:
        x = [v / 1000.0 for v in x]
    return x, y


plt.rcParams.update({
    "font.size": 40, "axes.labelsize": 40, "axes.titlesize": 40,
    "xtick.labelsize": 40, "ytick.labelsize": 40, "legend.fontsize": 40,
})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-legend", action="store_true")
    parser.add_argument("--two-thirds-width", action="store_true")
    parser.add_argument("--figure-scale", type=float, default=1.0)
    args = parser.parse_args()

    data = {}
    for cond, cond_label in CONDITIONS:
        series = []
        for prefix, label, color in VARIANTS:
            run_id = f"{prefix}_{cond}"
            path = os.path.join(RG, f"{run_id}.xvg")
            if not os.path.isfile(path):
                print(f"WARNING: missing {path}")
                continue
            t, rg = read_xvg(path)
            series.append((label, color, t, rg))
        data[cond] = series

    all_rg = [v for cond, _ in CONDITIONS for _, _, _, rg in data[cond] for v in rg]
    ymin, ymax = min(all_rg), max(all_rg)
    pad = 0.05 * (ymax - ymin)
    ymin, ymax = ymin - pad, ymax + pad

    base_width = 12.0 if args.two_thirds_width else 18.0
    width = base_width * args.figure_scale
    height = 5.5 * args.figure_scale
    fig, axes = plt.subplots(1, 3, figsize=(width, height), sharey=True)
    for ax, (cond, cond_label) in zip(axes, CONDITIONS):
        for label, color, t, rg in data[cond]:
            ax.plot(t, rg, color=color, ls="-", lw=1.6, label=label)
        ax.set_xlabel("Time (ns)")
        ax.set_title(cond_label)
        ax.set_xlim(0, 205)
        xticks = list(range(0, 201, 100))
        xlabels = [str(v) for v in xticks]
        if ax is not axes[0]:
            xlabels[0] = ""
        ax.set_xticks(xticks)
        ax.set_xticklabels(xlabels)
        ax.set_ylim(ymin, ymax)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("Rg (nm)")

    if args.no_legend:
        fig.subplots_adjust(wspace=0.08)
    else:
        handles, labels = axes[0].get_legend_handles_labels()
        fig.subplots_adjust(right=0.86, wspace=0.08)
        fig.legend(handles, labels, loc="center left", bbox_to_anchor=(0.87, 0.5),
                   frameon=False, borderaxespad=0.0)

    suffix = ""
    if args.no_legend:
        suffix += "_nolegend"
    if args.two_thirds_width:
        suffix += "_2third"
    out_png = os.path.join(OUTDIR, f"rg_combined{suffix}.png")
    out_svg = os.path.join(OUTDIR, f"rg_combined{suffix}.svg")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"wrote {out_png}  ({sum(len(data[c]) for c,_ in CONDITIONS)} series total)")


if __name__ == "__main__":
    main()
