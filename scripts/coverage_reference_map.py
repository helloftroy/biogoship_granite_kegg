#!/usr/bin/env python3
"""R111 figure (not a paper figure): where the ocean reference tiles sit relative to Bio-GO-SHIP.

Panel a: each clear reference tile (CLUSTER.md X8, all-OSTIA SST) coloured by its bio distance to the 5 nearest
  Bio-GO-SHIP tiles (d_bio; colour capped at the Bio-GO-SHIP leave-cruise-out 95th percentile). Light grey: reference
  points with no clear tile (cloud, night or no overpass). Black: the 1,215 Bio-GO-SHIP tiles.
Panel b: each clear reference tile coloured by the under-sampling ratio of its bio k = 30 cluster (area share /
  Bio-GO-SHIP tile share), log2 scale; orange = under-sampled, blue = over-sampled; a cluster with no Bio-GO-SHIP tile
  is drawn at the top of the scale.

Inputs: data/results/coverage_reference/ocean_reference_ostia/{reference_tiles.csv, clusters_bio_k30.csv},
        data/results/coverage_ostia/tile_distance_error.csv (Bio-GO-SHIP positions and leave-cruise-out d_bio)
Output: figures/output/coverage_reference_map.png/pdf
Usage: ~/miniforge3/bin/python3 scripts/coverage_reference_map.py
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "figures")]
from make_cruise_line import land_rings  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False})
RES = REPO / "data" / "results"
SEQ = LinearSegmentedColormap.from_list("seq", ["#dbe7f5", "#7aa6d6", "#2f6aad", "#0b2f61"])
DIV = LinearSegmentedColormap.from_list("div", ["#2f6aad", "#9db8d9", "#c8c8c8", "#f0b27a", "#c2580e"])


def base(ax):
    for r in land_rings():
        ax.fill(r[:, 0], r[:, 1], color="#e6e6e6", lw=0, zorder=0)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-80, 85)
    ax.set_aspect("equal")
    ax.set_xticks(range(-180, 181, 60))
    ax.set_yticks(range(-60, 61, 30))
    ax.tick_params(length=2)


def main():
    P = pd.read_csv(RES / "coverage_reference" / "ocean_reference_ostia" / "reference_tiles.csv")
    K = pd.read_csv(RES / "coverage_reference" / "ocean_reference_ostia" / "clusters_bio_k30.csv", index_col="cluster")
    T = pd.read_csv(RES / "coverage_ostia" / "tile_distance_error.csv")
    b = T[T["set"] == "Bio-GO-SHIP"]
    c = P[P["clear"]].copy()
    n = P[~P["clear"]]
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 6.4))

    ax = axes[0]
    base(ax)
    ax.scatter(n["lon"], n["lat"], s=2, color="#cfcfcf", lw=0, zorder=1, label=f"no clear tile (n = {len(n):,})")
    vmax = np.percentile(b["d_bio"], 95)
    sc = ax.scatter(c["lon"], c["lat"], c=c["d_bio"], cmap=SEQ, norm=Normalize(0.02, vmax), s=7, lw=0, zorder=2,
                    label=f"clear reference tile (n = {len(c):,})")  # fmt: skip
    ax.scatter(b["lon"], b["lat"], s=1.5, color="black", lw=0, zorder=3, label=f"Bio-GO-SHIP tile (n = {len(b):,})")
    cb = fig.colorbar(sc, ax=ax, shrink=0.7, pad=0.01, extend="max")
    cb.set_label("Bio distance to the 5 nearest Bio-GO-SHIP tiles\n(capped at the Bio-GO-SHIP leave-cruise-out 95th pct)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, markerscale=2.5, fontsize=6)
    ax.text(-0.06, 1.02, "a", transform=ax.transAxes, fontweight="bold", fontsize=9)

    ax = axes[1]
    base(ax)
    r = K["ratio"].replace(np.inf, 2**3)
    c["lr"] = np.log2(c["cl_bio"].astype(int).map(r))
    o = c.sort_values("lr", key=np.abs)
    sc = ax.scatter(o["lon"], o["lat"], c=o["lr"].clip(-3, 3), cmap=DIV, norm=Normalize(-3, 3), s=7, lw=0, zorder=2)
    ax.scatter(b["lon"], b["lat"], s=1.5, color="black", lw=0, zorder=3)
    cb = fig.colorbar(sc, ax=ax, shrink=0.7, pad=0.01, ticks=range(-3, 4))
    cb.ax.set_yticklabels(["1/8", "1/4", "1/2", "1", "2", "4", "8+"])
    cb.set_label("Under-sampling ratio of the tile's bio cluster\n(ocean area share / Bio-GO-SHIP tile share; k = 30)")
    ax.text(-0.06, 1.02, "b", transform=ax.transAxes, fontweight="bold", fontsize=9)
    fig.tight_layout()
    out = REPO / "figures" / "output" / "coverage_reference_map"
    fig.savefig(f"{out}.png", dpi=300)
    fig.savefig(f"{out}.pdf")


if __name__ == "__main__":
    main()
