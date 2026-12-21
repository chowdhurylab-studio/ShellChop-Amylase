#!/usr/bin/env python
"""Ca-binding-site RMSD vs time for all variants + WT, superimposed.

Makes three panels: apo, holo, TRIS. Frames are least-squares fitted on the
protein backbone; RMSD is measured on the Ca2+ ion plus all atoms of the four
Ca-binding residues (Asn, Gln, Asp, His) and first-shell water oxygens.
Uses precomputed per-run .npz files from figure-data/ca_site/.
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "figure-data")
OUTDIR = os.path.join(HERE, "..", "figures")
os.makedirs(OUTDIR, exist_ok=True)
SITE = os.path.join(DATA, "ca_site")

VARIANTS = [
    ("100_1aqm", "100_WT", "#1f77b4"),
    ("90_seqchop", "90_Seqchop", "#ff7f0e"),
    ("80_seqchop", "80_Seqchop", "#2ca02c"),
    ("70_shellchopesm", "70_Shellchop", "#d62728"),
    ("60_shellchopesm", "60_Shellchop", "#9467bd"),
    ("50_bagel", "50_Bagel", "#8c564b"),
]
CONDITIONS = [("apo", "Apo"), ("holo", "Holo"), ("trs", "TRIS")]


def read_series(run_id):
    path = os.path.join(SITE, f"{run_id}.npz")
    if not os.path.isfile(path):
        return None, None
    d = np.load(path, allow_pickle=True)
    t = d["time"]
    y = np.where(np.isnan(d["rmsd_all"]), d["rmsd_prot"], d["rmsd_all"])
    return t, y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-legend", action="store_true")
    parser.add_argument("--horizontal-scale", type=float, default=1.0)
    parser.add_argument("--vertical-scale", type=float, default=1.0)
    parser.add_argument("--font-scale", type=float, default=1.0)
    args = parser.parse_args()

    fs = 40 * args.font_scale
    plt.rcParams.update({
        "font.size": fs, "axes.labelsize": fs, "axes.titlesize": fs,
        "xtick.labelsize": fs, "ytick.labelsize": fs, "legend.fontsize": fs,
    })

    data = {}
    for cond, _ in CONDITIONS:
        series = []
        for prefix, label, color in VARIANTS:
            run_id = f"{prefix}_{cond}"
            t, y = read_series(run_id)
            if t is None:
                print(f"WARNING: missing {os.path.join(SITE, run_id + '.npz')}")
                continue
            series.append((label, color, t, y))
        data[cond] = series

    all_y = [v for cond, _ in CONDITIONS for _, _, _, y in data[cond] for v in y]
    if all_y:
        ymin, ymax = min(all_y), max(all_y)
        pad = 0.05 * (ymax - ymin) if ymax > ymin else 0.05
        ymin, ymax = min(0.0, ymin - pad), ymax + pad
    else:
        ymin, ymax = 0.0, 1.0

    width = 18.0 * args.horizontal_scale
    height = 5.5 * args.vertical_scale
    fig, axes = plt.subplots(1, 3, figsize=(width, height), sharey=True)
    for ax, (cond, cond_label) in zip(axes, CONDITIONS):
        for label, color, t, y in data[cond]:
            ax.plot(t, y, color=color, ls="-", lw=1.6, label=label)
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
    axes[0].set_ylabel("RMSD at the calcium\nbinding site (nm)")

    if args.no_legend:
        fig.subplots_adjust(wspace=0.08)
    else:
        handles, labels = [], []
        for ax in axes:
            handles, labels = ax.get_legend_handles_labels()
            if handles:
                break
        fig.subplots_adjust(right=0.86, wspace=0.08)
        if handles:
            fig.legend(handles, labels, loc="center left", bbox_to_anchor=(0.87, 0.5),
                       frameon=False, borderaxespad=0.0)

    suffix = "_nolegend" if args.no_legend else ""
    out_png = os.path.join(OUTDIR, f"ca_rmsd_combined{suffix}.png")
    out_svg = os.path.join(OUTDIR, f"ca_rmsd_combined{suffix}.svg")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"wrote {out_png}  ({sum(len(data[c]) for c, _ in CONDITIONS)} series total)")


if __name__ == "__main__":
    main()
