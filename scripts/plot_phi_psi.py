#!/usr/bin/env python3
"""Per-residue phi/psi (Ramachandran) subplots for apo and holo (PNG only)."""
import argparse
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import calc_dihedrals
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def collect(u, resids):
    residues = {r.resid: r for r in u.select_atoms("protein").residues}
    get = lambda r, n: residues[r].atoms.select_atoms(f"name {n}")[0]
    # atoms for phi: C(i-1), N(i), CA(i), C(i); psi: N(i), CA(i), C(i), N(i+1)
    a_prevC = [get(r - 1, "C") for r in resids]
    a_N = [get(r, "N") for r in resids]
    a_CA = [get(r, "CA") for r in resids]
    a_C = [get(r, "C") for r in resids]
    a_nextN = [get(r + 1, "N") for r in resids]
    names = {r: residues[r].resname for r in resids}

    phi = np.empty((u.trajectory.n_frames, len(resids)))
    psi = np.empty_like(phi)
    for i, ts in enumerate(u.trajectory):
        pC = np.array([a.position for a in a_prevC])
        N = np.array([a.position for a in a_N])
        CA = np.array([a.position for a in a_CA])
        C = np.array([a.position for a in a_C])
        nN = np.array([a.position for a in a_nextN])
        phi[i] = np.degrees(calc_dihedrals(pC, N, CA, C))
        psi[i] = np.degrees(calc_dihedrals(N, CA, C, nN))
    return phi, psi, names


def padded_square_limits(xs, ys, min_span=50.0, pad=0.10, q=(1, 99)):
    """Square window from robust (1-99%) data bounds, clamped to -180..180 deg.

    Using percentiles ignores rare 360-degree wrap jumps; if the data genuinely
    straddles the +/-180 boundary the window falls back to the full range.
    """
    x = np.asarray(xs)
    y = np.asarray(ys)
    xlo, xhi = np.percentile(x, q)
    ylo, yhi = np.percentile(y, q)
    sx = max((xhi - xlo) * (1 + 2 * pad), min_span)
    sy = max((yhi - ylo) * (1 + 2 * pad), min_span)
    span = min(max(sx, sy), 360.0)
    half = span / 2
    if half >= 180.0:
        return -180.0, 180.0, -180.0, 180.0
    cx = min(max(0.5 * (xlo + xhi), -180 + half), 180 - half)
    cy = min(max(0.5 * (ylo + yhi), -180 + half), 180 - half)
    return cx - half, cx + half, cy - half, cy + half


def draw(ax, phi, psi, color, limits):
    ax.scatter(phi, psi, s=5, alpha=0.35, color=color, edgecolors="none")
    ax.set_xlim(limits[0], limits[1])
    ax.set_ylim(limits[2], limits[3])
    ax.set_aspect("equal", adjustable="box")
    if limits[0] <= 0 <= limits[1]:
        ax.axvline(0, color="0.85", lw=0.6)
    if limits[2] <= 0 <= limits[3]:
        ax.axhline(0, color="0.85", lw=0.6)
    ax.grid(True, color="0.93", lw=0.5)
    ax.locator_params(nbins=4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--residues", nargs="+", type=int, required=True)
    ap.add_argument("--apo-gro", required=True)
    ap.add_argument("--apo-xtc", required=True)
    ap.add_argument("--holo-gro", required=True)
    ap.add_argument("--holo-xtc", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", choices=("column", "global"), default="column",
                    help="column: per-residue window common to apo+holo; "
                         "global: one window shared by every panel")
    args = ap.parse_args()

    plt.rcParams.update({"font.size": 24})

    ua = mda.Universe(args.apo_gro, args.apo_xtc)
    uh = mda.Universe(args.holo_gro, args.holo_xtc)
    phi_a, psi_a, names = collect(ua, args.residues)
    phi_h, psi_h, _ = collect(uh, args.residues)

    n = len(args.residues)
    if args.mode == "column":
        limits = [padded_square_limits(
            np.concatenate([phi_a[:, j], phi_h[:, j]]),
            np.concatenate([psi_a[:, j], psi_h[:, j]])) for j in range(n)]
    else:
        one = padded_square_limits(
            np.concatenate([phi_a.ravel(), phi_h.ravel()]),
            np.concatenate([psi_a.ravel(), psi_h.ravel()]))
        limits = [one] * n

    fig, axes = plt.subplots(2, n, figsize=(max(12, 3.7 * n), 6.4),
                             squeeze=False, sharex=False, sharey=False)
    rows = [("Apo", phi_a, psi_a, "#1f77b4"), ("Holo", phi_h, psi_h, "#d62728")]
    for row, (lab, phi, psi, color) in enumerate(rows):
        for col, r in enumerate(args.residues):
            ax = axes[row, col]
            draw(ax, phi[:, col], psi[:, col], color, limits[col])
            if row == 0:
                ax.set_title(f"{names[r].capitalize()}{r}", fontsize=26)
            if col == 0:
                ax.set_ylabel(f"{lab}\n\u03c8 (\u00b0)", fontsize=28)
            if row == 1:
                ax.set_xlabel("\u03c6 (\u00b0)", fontsize=26)
            ax.tick_params(labelsize=16)

    fig.tight_layout(w_pad=0.8)
    fig.savefig(args.out, dpi=300)
    print("wrote", args.out)

    print("\nresidue  state   phi_mean  phi_std  psi_mean  psi_std")
    for col, r in enumerate(args.residues):
        for lab, phi, psi in [("apo", phi_a, psi_a), ("holo", phi_h, psi_h)]:
            print(f"{r:7d}  {lab:4s}  {phi[:,col].mean():8.1f} {phi[:,col].std():7.1f}"
                  f"  {psi[:,col].mean():8.1f} {psi[:,col].std():7.1f}")


if __name__ == "__main__":
    main()
