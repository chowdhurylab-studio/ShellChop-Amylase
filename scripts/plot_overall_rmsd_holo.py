#!/usr/bin/env python
"""Overall backbone RMSD vs time for the six holo (ligand-bound) systems only.

Legend order: descending system size (100 -> 50).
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

HOLO = [
    ("100_1aqm_holo", "100_WT", "#1f77b4"),
    ("90_seqchop_holo", "90_SeqChop", "#ff7f0e"),
    ("80_seqchop_holo", "80_SeqChop", "#2ca02c"),
    ("70_shellchopesm_holo", "70_ShellChop", "#d62728"),
    ("60_shellchopesm_holo", "60_ShellChop", "#9467bd"),
    ("50_bagel_holo", "50_Bagel", "#8c564b"),
]

plt.rcParams.update({
    "font.size": 20, "axes.labelsize": 20, "axes.titlesize": 20,
    "xtick.labelsize": 20, "ytick.labelsize": 20, "legend.fontsize": 20,
})

fig, ax = plt.subplots(figsize=(8, 6))
plotted = 0
for run_id, label, color in HOLO:
    path = os.path.join(RMSD, f"{run_id}.xvg")
    if not os.path.isfile(path):
        print(f"WARNING: missing {path}")
        continue
    t, rmsd = read_xvg(path)
    ax.plot(t, rmsd, color=color, ls="-", lw=1.6, label=label)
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
                handletextpad=0.4, labelspacing=0.3, borderpad=0.3)
for line in leg.get_lines():
    line.set_linewidth(2.0)

out_png = os.path.join(OUTDIR, "rmsd_vs_time_holo.png")
out_svg = os.path.join(OUTDIR, "rmsd_vs_time_holo.svg")
fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.1)
fig.savefig(out_svg, bbox_inches="tight", pad_inches=0.1)
print(f"plotted {plotted} curves -> {out_png}, {out_svg}")
