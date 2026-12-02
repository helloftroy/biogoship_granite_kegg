#!/usr/bin/env python3
"""R107 figure (not a paper figure): per-tile state error against distance, before and after removing mean offsets.

Rows: top = as R106 (coverage_error.png); bottom = each dataset's mean residual removed (the Figure 4c offset,
leave one date out: Tara, Monterey Bay, JGI other sites one group each, EMO BON per size fraction) and, for
Bio-GO-SHIP, the held-out cruise's own mean residual (leave one tile out). Columns: bio distance, raw 512-d distance.
Black line: median of the Bio-GO-SHIP tiles in 10 distance bins, in the same row's error.

Input: data/results/coverage/tile_distance_error_offset.csv (scripts/coverage_offset.py)
Output: figures/output/coverage_error_offset.png/pdf
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from coverage_error_figure import SETS  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False})


def main():
    R = pd.read_csv(REPO / "data" / "results" / "coverage" / "tile_distance_error_offset.csv")
    R = R[R["rmse_states_off"].notna()]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.0), sharey=True, sharex="col")
    for i, (ecol, rowlab) in enumerate((("rmse_states", "no offset removed"), ("rmse_states_off", "mean offset removed"))):
        for j, (dcol, xl) in enumerate((("d_bio", "Bio distance to the 5 nearest training tiles\n(predicted state fractions)"),
                                        ("d_raw512", "Raw distance to the 5 nearest training tiles\n(full 512-d Granite embedding, standardised)"))):  # fmt: skip
            ax = axes[i, j]
            for s, lab, m, sz, col in SETS:
                g = R[R["set"] == s]
                ax.scatter(g[dcol], g[ecol], marker=m, s=sz, color=col, alpha=0.55 if s == "Bio-GO-SHIP" else 0.85,
                           lw=0, label=f"{lab} (n = {len(g)})", zorder=2 if s == "Bio-GO-SHIP" else 3)  # fmt: skip
            b = R[R["set"] == "Bio-GO-SHIP"]
            med = b.groupby(pd.qcut(b[dcol], 10), observed=True)[[dcol, ecol]].median()
            ax.plot(med[dcol], med[ecol], color="#222222", lw=1.4, zorder=4, label="Bio-GO-SHIP median (10 bins)")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ticks = [0.03, 0.05, 0.1, 0.2, 0.3] if dcol == "d_bio" else [3, 5, 10, 20, 30]
            ax.set_xticks(ticks)
            ax.set_xticklabels([f"{v:g}" for v in ticks])
            ax.minorticks_off()
            if i == 1:
                ax.set_xlabel(xl)
            ax.text(-0.12 if j == 0 else -0.06, 1.03, "abcd"[2 * i + j], transform=ax.transAxes, fontsize=10, fontweight="bold")
        axes[i, 0].set_ylabel(f"State RMSE per tile, {rowlab}")
    axes[0, 0].set_yticks([0.01, 0.02, 0.05, 0.1, 0.2, 0.3])
    axes[0, 0].set_yticklabels(["0.01", "0.02", "0.05", "0.1", "0.2", "0.3"])
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, fontsize=6.5, frameon=False, handletextpad=0.3, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(REPO / "figures" / "output" / f"coverage_error_offset.{ext}", dpi=300)


if __name__ == "__main__":
    main()
