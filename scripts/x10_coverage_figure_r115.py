#!/usr/bin/env python3
"""R115 figure (not a paper figure): seasonal reference tiles (CLUSTER.md X10, round 1) against Bio-GO-SHIP in Granite space.

d_granite = mean distance to the 5 nearest Bio-GO-SHIP tiles in the Granite PCA space of scripts/granite_cluster_check.py
--ref x10 (fitted on the X10 tiles, 32 PCs); it correlates with prediction error (Spearman 0.46 Bio-GO-SHIP, 0.54 external).
a  Map: one dot per point, median d_granite over its clear seasons; colour capped at the Bio-GO-SHIP leave-cruise-out
   95th percentile. Black: Bio-GO-SHIP tiles.
b  d_granite by distance to the coast (Natural Earth 10 m): median and quartiles per bin; dashed lines = Bio-GO-SHIP
   leave-cruise-out median and 90th percentile.
c  Median d_granite by latitude band, hemisphere and season.
Inputs: data/results/coverage_reference/granite_clusters_x10_ostia/tiles.csv, data/external/seasonal_reference/points.csv
Output: figures/output/x10_coverage_r115.png/pdf
Usage: ~/miniforge3/bin/python3 scripts/x10_coverage_figure_r115.py (superseded by x10_coverage_figure.py, R116)
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts")]
from coverage_reference_map import SEQ, base  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})  # fmt: skip
SEASONS = ["DJF", "MAM", "JJA", "SON"]


def main():
    T = pd.read_csv(REPO / "data" / "results" / "coverage_reference" / "granite_clusters_x10_ostia" / "tiles.csv")
    P = pd.read_csv(REPO / "data" / "external" / "seasonal_reference" / "points.csv").set_index("point_id")
    r = T[T["set"] == "reference"].join(P[["coast_km"]], on="point_id")
    b = T[T["set"] == "Bio-GO-SHIP"]
    p50, p90, p95 = b["d_granite"].quantile([0.5, 0.9, 0.95])

    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.35, wspace=0.35)
    ax = fig.add_subplot(gs[0, :])
    base(ax)
    m = r.groupby("point_id").agg(lon=("lon", "first"), lat=("lat", "first"), d=("d_granite", "median")).sort_values("d")
    sc = ax.scatter(m["lon"], m["lat"], c=m["d"], cmap=SEQ, norm=Normalize(m["d"].min(), p95), s=3, lw=0, zorder=2,
                    label=f"X10 point (n = {len(m):,})")  # fmt: skip
    ax.scatter(b["lon"], b["lat"], s=1.2, color="black", lw=0, zorder=3, label=f"Bio-GO-SHIP tile (n = {len(b):,})")
    cb = fig.colorbar(sc, ax=ax, shrink=0.75, pad=0.01, extend="max")
    cb.set_label("Granite distance to the 5 nearest\nBio-GO-SHIP tiles (median over seasons)")
    lg = ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, markerscale=3, fontsize=6)
    lg.legend_handles[0].set_facecolor("#2f6aad"); lg.legend_handles[0].set_array(None)
    ax.text(-0.06, 1.02, "a", transform=ax.transAxes, fontweight="bold", fontsize=9)

    ax = fig.add_subplot(gs[1, 0])
    edges = [0, 10, 25, 50, 100, 300, 1000, 5000]
    labels = ["0-10", "10-25", "25-50", "50-100", "100-300", "300-1k", ">1k"]
    r["cb"] = pd.cut(r["coast_km"], edges, labels=labels)
    q = r.groupby("cb", observed=True)["d_granite"].quantile([0.25, 0.5, 0.75]).unstack()
    x = np.arange(len(q))
    ax.vlines(x, q[0.25], q[0.75], color="#2f6aad", lw=2)
    ax.plot(x, q[0.5], "o", color="#0b2f61", ms=4)
    for v, lab in ((p50, "Bio-GO-SHIP median"), (p90, "Bio-GO-SHIP 90th pct")):
        ax.axhline(v, color="#888888", lw=0.7, ls="--")
        ax.text(len(q) - 0.5, v + 0.1, lab, fontsize=6, color="#666666", va="bottom", ha="right", bbox=dict(fc="white", ec="none", pad=0.5))
    ax.set_xticks(x, q.index, rotation=30)
    ax.set_xlabel("Distance to the coast (km)")
    ax.set_ylabel("Granite distance to Bio-GO-SHIP")
    ax.text(-0.2, 1.02, "b", transform=ax.transAxes, fontweight="bold", fontsize=9)

    ax = fig.add_subplot(gs[1, 1])
    r["band"] = pd.cut(r["lat"].abs(), [0, 23.5, 40, 70], labels=["0-23", "23-40", "40-70"])
    r["hemi"] = np.where(r["lat"] >= 0, "N", "S")
    h = r.pivot_table(index=["hemi", "band"], columns="season", values="d_granite", aggfunc="median", observed=True)[SEASONS]
    order = [("N", "40-70"), ("N", "23-40"), ("N", "0-23"), ("S", "0-23"), ("S", "23-40"), ("S", "40-70")]
    h = h.reindex(order)
    im = ax.imshow(h.to_numpy(), cmap=SEQ, aspect="auto", vmin=np.nanmin(h.to_numpy()), vmax=np.nanmax(h.to_numpy()))
    for i in range(h.shape[0]):
        for j in range(h.shape[1]):
            v = h.iat[i, j]
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6, color="white" if v > np.nanmean(h.to_numpy()) else "black")
    ax.set_xticks(range(4), SEASONS)
    ax.set_yticks(range(len(order)), [f"{b_}° {hm}" for hm, b_ in order])
    ax.set_xlabel("Season (calendar months)")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.02)
    cb.set_label("Median Granite distance")
    ax.text(-0.3, 1.02, "c", transform=ax.transAxes, fontweight="bold", fontsize=9)

    out = REPO / "figures" / "output"
    for ext in ("png", "pdf"):
        fig.savefig(out / f"x10_coverage_r115.{ext}", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
