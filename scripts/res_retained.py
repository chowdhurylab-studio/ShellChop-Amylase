import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick

# Prepare data
shells = [f"Shell {i}" for i in range(1, 10)]
data_counts = {
    "WT":           [23, 64, 114, 96, 55, 44, 32, 18, 2],
    "90_SeqChop":   [23, 64, 114, 90, 44, 34, 24, 11, 0],
    "80_SeqChop":   [23, 64, 114, 83, 35, 26, 16,  2, 0],
    "70_ShellChop": [23, 64, 114, 90, 20,  8,  0,  0, 0],
    "60_ShellChop": [23, 64, 111, 54, 13,  8,  0,  0, 0],
    "50_Bagel":     [21, 53,  78, 53, 21, 13,  0,  0, 0],
}

df_counts = pd.DataFrame(data_counts, index=shells)
df_frac = df_counts.div(df_counts["WT"], axis=0) * 100.0

# Configure all font sizes to 20
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 20,
    "axes.labelsize": 20,
    "xtick.labelsize": 20,
    "ytick.labelsize": 20,
    "axes.linewidth": 1.5,
    "xtick.major.width": 1.5,
    "ytick.major.width": 1.5,
})

fig, ax2 = plt.subplots(figsize=(8, 6))
fig.patch.set_facecolor("white")

# Shaded zone highlighting Inner Core Shells 1-3
ax2.axvspan(0.75, 3.25, color="#E8F4FD", alpha=0.65, zorder=0)

variants = list(df_counts.columns)
shell_nums = np.arange(1, 10)

# Updated color scheme as requested:
# WT: black, 90: orange, 80: green, 70: red, 60: violet, 50: brown
variant_styles = {
    "WT":           {"color": "#000000", "ls": ":",  "marker": "o", "lw": 3.0, "ms": 9, "alpha": 0.75},
    "90_SeqChop":   {"color": "#FF8F00", "ls": "--", "marker": "s", "lw": 3.0, "ms": 9, "alpha": 0.85},
    "80_SeqChop":   {"color": "#2E7D32", "ls": "--", "marker": "^", "lw": 3.0, "ms": 10, "alpha": 0.85},
    "70_ShellChop": {
        "color": "#D32F2F",
        "ls": "-",
        "marker": "D",
        "lw": 4.0,
        "ms": 10,
        "alpha": 1.0,
    },
    "60_ShellChop": {
        "color": "#7B1FA2",
        "ls": "-",
        "marker": "o",
        "lw": 4.0,
        "ms": 10,
        "alpha": 1.0,
    },
    "50_Bagel":     {"color": "#5D4037", "ls": "-.", "marker": "X", "lw": 4.0, "ms": 11, "alpha": 0.95},
}

for var in variants:
    st = variant_styles[var]
    ax2.plot(
        shell_nums,
        df_frac[var].values,
        label=var,
        color=st["color"],
        linestyle=st["ls"],
        marker=st["marker"],
        linewidth=st["lw"],
        markersize=st["ms"],
        alpha=st["alpha"],
        zorder=4 if "Shellchop" in var or "BAGEL" in var else 2,
    )

ax2.set_xticks(shell_nums)
ax2.set_xticklabels([str(i) for i in shell_nums])
ax2.set_xlabel("Shell")
ax2.set_ylabel("Residues Retained per Shell (%)")
ax2.set_xlim(0.75, 9.25)
ax2.set_ylim(-4, 118)
ax2.yaxis.set_major_formatter(mtick.PercentFormatter())
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.grid(True, linestyle="--", alpha=0.35, zorder=0)

# Place the legend in the bottom left
ax2.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="none", fontsize=16)

plt.tight_layout()
plt.show()