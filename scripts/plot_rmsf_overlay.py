#!/usr/bin/env python3
"""Overlay residue-wise C-alpha RMSF curves (PNG only, 8x6 in, font 20)."""
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_xvg(path):
    x, y = [], []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line[0] in "#@":
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            x.append(float(parts[0]))
            y.append(float(parts[1]))
    return np.asarray(x), np.asarray(y)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--curve", nargs=3, action="append", metavar=("LABEL", "XVG", "COLOR"),
                    required=True, help="label, xvg path, matplotlib color")
    ap.add_argument("--title", default="")
    ap.add_argument("--ymax", type=float, default=None)
    ap.add_argument("--mark", action="append", default=[], metavar="RES:LABEL",
                    help="residue to mark with a vertical line and a label")
    ap.add_argument("--dot", action="append", default=[], metavar="RES:LABEL",
                    help="residue to mark with a small dot on every curve")
    args = ap.parse_args()

    plt.rcParams.update({
        "font.size": 23,
        "axes.labelsize": 23,
        "axes.titlesize": 23,
        "xtick.labelsize": 21,
        "ytick.labelsize": 21,
        "legend.fontsize": 18,
        "figure.figsize": (8, 6),
    })

    fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
    ymax_data = 0.0
    curves = []
    for label, path, color in args.curve:
        x, y = read_xvg(path)
        ax.plot(x, y, color=color, lw=1.6, label=label)
        curves.append((label, x, y, color))
        ymax_data = max(ymax_data, float(y.max()))
        print(f"{label:35s} n={len(x):4d}  mean={y.mean():.4f}  max={y.max():.4f}  argmax={int(x[y.argmax()])}")

    ax.set_xlabel("Residue number")
    ax.set_ylabel("C\u03b1 RMSF (nm)")
    if args.title:
        ax.set_title(args.title)
    if args.ymax is not None:
        ax.set_ylim(0, args.ymax)
    else:
        head = 1.24 if args.mark else (1.16 if args.dot else 1.05)
        ax.set_ylim(0, ymax_data * head)
    ax.set_xlim(0, None)
    ax.grid(True, color="0.85", lw=0.6)

    top = ax.get_ylim()[1]
    for spec in args.mark:
        res, label = spec.split(":", 1)
        ax.axvline(float(res), color="0.40", ls=":", lw=1.3, zorder=1)
        ax.text(float(res), top * 0.99, label, ha="center", va="top",
                fontsize=11, color="0.25", zorder=5)

    for spec in args.dot:
        res, label = spec.split(":", 1)
        r = float(res)
        vals = []
        for _, x, y, color in curves:
            i = int(np.argmin(np.abs(x - r)))
            vals.append((float(y[i]), color))
            ax.plot(x[i], y[i], "o", ms=5.0, color=color, mec="white",
                    mew=0.5, zorder=6)
        # compact label near the higher dot; nudge neighbours apart
        ymax = max(v for v, _ in vals)
        if r in (135.0,):
            ax.text(r - 5, ymax + 0.008, label, ha="right", va="bottom",
                    fontsize=15, color="0.15", zorder=7)
        elif r in (144.0,):
            ax.text(r + 5, ymax + 0.008, label, ha="left", va="bottom",
                    fontsize=15, color="0.15", zorder=7)
        else:
            ax.text(r + 4, ymax + 0.008, label, ha="left", va="bottom",
                    fontsize=15, color="0.15", zorder=7)

    ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(args.out, dpi=300)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
