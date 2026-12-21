#!/usr/bin/env python
"""Ca-O distance distributions for holo/TRIS systems.

Plots distributions (nm) from Ca2+ to coordinating protein oxygens and to
first-shell water oxygens. Uses precomputed distances from
figure-data/ca_o_dist/ca_o_dist_data.npz.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "figure-data")
OUTDIR = os.path.join(HERE, "..", "figures")
os.makedirs(OUTDIR, exist_ok=True)

NPZ = os.path.join(DATA, "ca_o_dist", "ca_o_dist_data.npz")

VARIANTS = [
    ("100_1aqm",        "100_WT",       "#1f77b4"),
    ("90_seqchop",      "90_Seqchop",   "#ff7f0e"),
    ("80_seqchop",      "80_Seqchop",   "#2ca02c"),
    ("70_shellchopesm", "70_Shellchop", "#d62728"),
    ("60_shellchopesm", "60_Shellchop", "#9467bd"),
    ("50_bagel",        "50_Bagel",     "#8c564b"),
]
CONDITIONS = [("holo", "Holo"), ("trs", "TRIS")]

plt.rcParams.update({
    "font.size": 22, "axes.labelsize": 22, "axes.titlesize": 22,
    "xtick.labelsize": 22, "ytick.labelsize": 22, "legend.fontsize": 20,
})


def density(values, bins):
    h, edges = np.histogram(values, bins=bins, density=True)
    ctr = 0.5 * (edges[:-1] + edges[1:])
    return ctr, h


def main():
    d = np.load(NPZ, allow_pickle=True)
    bins = np.linspace(0.15, 0.80, 80)

    data = {}
    for cond, _ in CONDITIONS:
        series = []
        for prefix, label, color in VARIANTS:
            run_id = f"{prefix}_{cond}"
            pk = f"{run_id}__prot"
            wk = f"{run_id}__wat"
            if pk not in d or wk not in d:
                print(f"{run_id}: missing in data, skipping")
                series.append((label, color, None))
                continue
            prot_d = d[pk]
            wat_all = d[wk]
            series.append((label, color, (prot_d, wat_all)))
            print(f"{run_id}: prot {prot_d.shape} water_n={len(wat_all)}")
        data[cond] = series

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.5), sharey=True)
    for ax, (cond, cond_label) in zip(axes, CONDITIONS):
        for label, color, item in data[cond]:
            if item is None:
                continue
            prot_d, wat_all = item
            x, y = density(prot_d.ravel(), bins)
            ax.plot(x, y, color=color, lw=1.8, ls="-", label=label)
            if len(wat_all):
                xw, yw = density(wat_all, bins)
                ax.plot(xw, yw, color=color, lw=1.5, ls=":", label="_nolegend_")
        ax.set_xlabel("Ca-O distance (nm)")
        ax.set_title(cond_label)
        ax.set_xlim(0.15, 0.60)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("Density")

    handles, labels = axes[0].get_legend_handles_labels()
    from matplotlib.lines import Line2D
    style_handles = [
        Line2D([0], [0], color="0.25", lw=1.8, ls="-", label="Protein O"),
        Line2D([0], [0], color="0.25", lw=1.5, ls=":", label="Water O"),
    ]
    all_handles = handles + style_handles
    all_labels = labels + [h.get_label() for h in style_handles]
    axes[-1].legend(all_handles, all_labels, loc="best", frameon=False, fontsize=20)
    fig.subplots_adjust(wspace=0.08)

    out_png = os.path.join(OUTDIR, "ca_o_dist_holo.png")
    out_svg = os.path.join(OUTDIR, "ca_o_dist_holo.svg")
    out_png2 = os.path.join(OUTDIR, "ca_o_dist.png")
    out_svg2 = os.path.join(OUTDIR, "ca_o_dist.svg")
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(out_png2, dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(out_svg2, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"wrote {out_png}, {out_svg}")


if __name__ == "__main__":
    main()
