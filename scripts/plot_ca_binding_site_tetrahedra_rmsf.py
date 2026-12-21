#!/usr/bin/env python
"""Compare Ca2+ coordination-site (tetrahedra/ligand) RMSF profiles across holo variants.

Plots Ca-relative RMSF (nm) for each coordinating atom (protein ligands + water
slots) per variant, and a delta panel relative to 100_WT.
Uses precomputed per-run .npz files from figure-data/ca_site/.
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
SITE = os.path.join(DATA, "ca_site")

HOLO = [
    ("100_1aqm_holo", "100_WT", "#1f1f1f"),
    ("90_seqchop_holo", "90_Seqchop", "#1f77b4"),
    ("80_seqchop_holo", "80_Seqchop", "#2ca02c"),
    ("70_shellchopesm_holo", "70_Shellchop", "#ff7f0e"),
    ("60_shellchopesm_holo", "60_Shellchop", "#d62728"),
    ("50_bagel_holo", "50_Bagel", "#9467bd"),
]

# Canonical ligand roles (same order across variants)
ROLES = ["Asn OD1", "Gln O", "Asp OD1", "Asp OD2", "His O", "W1", "W2", "W3"]

plt.rcParams.update({
    "font.size": 13, "axes.labelsize": 13, "axes.titlesize": 14,
    "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 10,
})


def get_profile(run_id):
    d = np.load(os.path.join(SITE, f"{run_id}.npz"), allow_pickle=True)
    mask = d["coord_mask"]
    prot = d["rmsf_carel"][mask]  # 5 values in canonical order
    slot_rmsf = np.full(3, np.nan)
    slot_occ = np.full(3, np.nan)
    occ = d["slot_occ"]
    for k in range(min(3, len(occ))):
        slot_occ[k] = occ[k]
        if occ[k] > 0.05 and np.isfinite(d["slot_rmsf_rel"][k]):
            slot_rmsf[k] = d["slot_rmsf_rel"][k]
    vals = np.concatenate([prot, slot_rmsf])
    return vals, slot_occ, float(d["bound"].mean()), float(d["ca_rmsf"][0])


def main():
    profiles = {}
    meta = {}
    for rid, lab, color in HOLO:
        vals, occ, bound, ca = get_profile(rid)
        profiles[lab] = vals
        meta[lab] = dict(occ=occ, bound=bound, ca=ca, color=color)

    wt = profiles["100_WT"]
    x = np.arange(len(ROLES))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 8.8), sharex=True,
                                    gridspec_kw={"height_ratios": [2, 1.2]})
    cap1, cap2 = 0.62, 0.62

    for rid, lab, color in HOLO:
        y = profiles[lab].copy()
        lw = 2.6 if lab == "100_WT" else 1.8
        ms = 7 if lab == "100_WT" else 5.5
        z = 5 if lab == "100_WT" else 3
        mfc = color if lab == "100_WT" else "white"
        off = np.isfinite(y) & (y > cap1)
        y_plot = np.where(off, cap1, y)
        ax1.plot(x, y_plot, "-o", color=color, lw=lw, ms=ms, mfc=mfc, mec=color,
                 zorder=z, label=lab)
        if off.any():
            for xi, yi in zip(x[off], profiles[lab][off]):
                ax1.annotate(f"{yi:.2f}", (xi, cap1 - 0.01), color=color, fontsize=7.5,
                             ha="center", va="top", rotation=90)
                ax1.plot([xi], [cap1], marker="^", color=color, ms=7, zorder=6, clip_on=False)
    ax1.set_ylim(0, cap1)
    ax1.set_ylabel("Ca-relative RMSF (nm)")
    ax1.set_title("Ca$^{2+}$ binding-site flexibility profile (holo variants)")
    ax1.axvspan(4.5, 7.5, color="0.93", zorder=0)
    ax1.text(6.0, 0.005, "water slots", ha="center", va="bottom", fontsize=9, color="0.4")
    ax1.grid(axis="y", alpha=0.3)
    ax1.legend(ncol=3, loc="upper left", frameon=False)

    for rid, lab, color in HOLO:
        if lab == "100_WT":
            continue
        y = (profiles[lab] - wt).copy()
        off = np.isfinite(y) & (y > cap2)
        y_plot = np.where(off, cap2, y)
        ax2.plot(x, y_plot, "-o", color=color, lw=1.8, ms=5.5, mfc="white", mec=color,
                 label=f"{lab} - 100_WT")
        if off.any():
            for xi, yi in zip(x[off], (profiles[lab] - wt)[off]):
                ax2.annotate(f"{yi:.2f}", (xi, cap2 - 0.01), color=color, fontsize=7.5,
                             ha="center", va="top", rotation=90)
                ax2.plot([xi], [cap2], marker="^", color=color, ms=7, zorder=6, clip_on=False)
    ax2.axhline(0, color="#1f1f1f", lw=1.5, ls="--", zorder=2, label="100_WT baseline")
    ax2.axvspan(4.5, 7.5, color="0.93", zorder=0)
    ax2.set_ylim(-0.35, cap2)
    ax2.set_ylabel("Delta RMSF vs 100_WT (nm)")
    ax2.set_xlabel("Ca$^{2+}$ coordinating atom / water slot")
    ax2.grid(axis="y", alpha=0.3)
    ax2.legend(ncol=2, loc="upper left", frameon=False, fontsize=9)

    ax2.set_xticks(x)
    ax2.set_xticklabels(ROLES)
    for ax in (ax1, ax2):
        ax.set_xlim(-0.4, len(ROLES) - 0.6)

    fig.tight_layout()
    out_png = os.path.join(OUTDIR, "ca_rmsf_profile_compare.png")
    out_svg = os.path.join(OUTDIR, "ca_rmsf_profile_compare.svg")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out_png}, {out_svg}")


if __name__ == "__main__":
    main()
