#!/usr/bin/env python
"""Overall backbone RMSD vs time for all 18 amylase-shell systems.

Legend order: descending system size (100 -> 50), and within each size
apo, holo, trs.
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "figure-data")
OUTDIR = os.path.join(HERE, "..", "figures")
os.makedirs(OUTDIR, exist_ok=True)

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
            y.append(float(parts[1]))
    return x, y

RMSD = os.path.join(DATA, "rmsd")

SIZES = [
    ("100", "100_1aqm"),
    ("90", "90_seqchop"),
    ("80", "80_seqchop"),
    ("70", "70_shellchopesm"),
    ("60", "60_shellchopesm"),
    ("50", "50_bagel"),
]
STATES = ["apo", "holo", "trs"]
LINESTYLES = {"apo": "-", "holo": "--", "trs": ":"}
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]

plt.rcParams.update({
    "font.size": 20, "axes.labelsize": 20, "axes.titlesize": 20,
    "xtick.labelsize": 20, "ytick.labelsize": 20, "legend.fontsize": 20,
})

fig, ax = plt.subplots(figsize=(8, 6))
plotted = 0
for (label, run_prefix), color in zip(SIZES, COLORS):
    for state in STATES:
        run_id = f"{run_prefix}_{state}"
        path = os.path.join(RMSD, f"{run_id}.xvg")
        if not os.path.isfile(path):
            print(f"WARNING: missing {path}")
            continue
        t, rmsd = read_xvg(path)
        ax.plot(t, rmsd, color=color, ls=LINESTYLES[state], lw=1.6,
                label=f"{label} {state}")
        plotted += 1

ax.set_xlabel("Time (ns)")
ax.set_ylabel("RMSD (nm)")
ax.set_xlim(0, 205)
ax.set_ylim(bottom=0)
ax.margins(x=0.01)
ax.set_xticks(range(0, 201, 50))
ax.grid(alpha=0.3)

fig.tight_layout()
leg = ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), ncol=1,
                frameon=True, framealpha=0.9, handlelength=1.6,
                handletextpad=0.4, labelspacing=0.1, borderpad=0.25)
for line in leg.get_lines():
    line.set_linewidth(2.0)

out_png = os.path.join(OUTDIR, "rmsd_vs_time.png")
out_svg = os.path.join(OUTDIR, "rmsd_vs_time.svg")
fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.1)
fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.1)
print(f"plotted {plotted} curves -> {out_png}, {out_svg}")
