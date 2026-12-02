#!/usr/bin/env python3
"""R106 figure (not a paper figure): per-tile community-state error against distance to the training tiles.

a  bio distance: mean distance to the 5 nearest training tiles in predicted-state space (8 predicted joint state
   fractions; the embedding seen only through the state model)
b  raw distance: the same on the full standardised 512-d Granite embedding
Error: RMSE of the 8 state fractions per tile, sqrt(mean over states of (obs - pred)^2). Bio-GO-SHIP tiles are scored
with their cruise held out (training = other 12 cruises); external tiles with the Bio-GO-SHIP model alone (training =
all Bio-GO-SHIP tiles). Black line: median of the Bio-GO-SHIP tiles in 10 distance bins.

Input: data/results/coverage/tile_distance_error.csv (scripts/coverage_error.py)
Output: figures/output/coverage_error.png/pdf
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False})
SETS = [("Bio-GO-SHIP", "Bio-GO-SHIP (cruise held out)", "o", 5, "#a9a8a3"), ("Tara Pacific", "Tara Pacific", "^", 14, "#6A3D9A"),
        ("EMO BON", "EMO BON", "s", 12, "#E31A1C"), ("Monterey Bay", "JGI Monterey Bay", "*", 40, "#1A1A1A"),
        ("JGI other sites", "JGI other sites", "D", 12, "#1F78B4")]  # fmt: skip


def main():
    R = pd.read_csv(REPO / "data" / "results" / "coverage" / "tile_distance_error.csv")
    R["rmse"] = np.sqrt(R["err_states"] / 8)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), sharey=True)
    for ax, dcol, xl in ((axes[0], "d_bio", "Bio distance to the 5 nearest training tiles\n(predicted state fractions)"),
                         (axes[1], "d_raw512", "Raw distance to the 5 nearest training tiles\n(full 512-d Granite embedding, standardised)")):  # fmt: skip
        for s, lab, m, sz, col in SETS:
            g = R[R["set"] == s]
            ax.scatter(g[dcol], g["rmse"], marker=m, s=sz, color=col, alpha=0.55 if s == "Bio-GO-SHIP" else 0.85,
                       lw=0, label=f"{lab} (n = {len(g)})", zorder=2 if s == "Bio-GO-SHIP" else 3)  # fmt: skip
        b = R[R["set"] == "Bio-GO-SHIP"]
        q = pd.qcut(b[dcol], 10)
        med = b.groupby(q, observed=True)[[dcol, "rmse"]].median()
        ax.plot(med[dcol], med["rmse"], color="#222222", lw=1.4, zorder=4, label="Bio-GO-SHIP median (10 bins)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(xl)
        ticks = [0.03, 0.05, 0.1, 0.2, 0.3] if dcol == "d_bio" else [3, 5, 10, 20, 30]
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{v:g}" for v in ticks])
        ax.minorticks_off()
    axes[0].set_ylabel("Error per tile: RMSE of the 8 state fractions")
    axes[0].set_yticks([0.02, 0.05, 0.1, 0.2, 0.3])
    axes[0].set_yticklabels(["0.02", "0.05", "0.1", "0.2", "0.3"])
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, fontsize=6.5, frameon=False, handletextpad=0.3, columnspacing=1.2)
    for ax, t in zip(axes, "ab"):
        ax.text(-0.12, 1.02, t, transform=ax.transAxes, fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(REPO / "figures" / "output" / f"coverage_error.{ext}", dpi=300)


if __name__ == "__main__":
    main()
