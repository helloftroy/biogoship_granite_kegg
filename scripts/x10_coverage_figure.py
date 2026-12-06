#!/usr/bin/env python3
"""R116 figure (not a paper figure): X10 seasonal reference tiles (round 1) against Bio-GO-SHIP, continuous Granite distance.

d = mean Granite distance to the 5 nearest Bio-GO-SHIP tiles (scripts/coverage_distance.py). Beyond p90 = farther than
the 90th percentile of Bio-GO-SHIP's leave-cruise-out distances (by construction 10% of Bio-GO-SHIP tiles are beyond).
a  Map: share of X10 tiles beyond p90 per 5 deg cell (all seasons; cells with >= 5 tiles). Black: Bio-GO-SHIP tiles.
b  Share beyond p90 by distance to the coast (Natural Earth 10 m), with 95% Wilson intervals; dashed = 0.10.
c  Share beyond p90 by latitude band, hemisphere and season (|lat| <= 70).
d  d vs state error (sum of squares over the 8 states): Bio-GO-SHIP leave-cruise-out (grey), external sets zero-shot
   (colours); black line = expected error, the isotonic calibration on Bio-GO-SHIP; dashed = p90.
Inputs: data/results/coverage_reference/distance_x10_ostia/{tiles.csv, calibration.csv}
Output: figures/output/x10_coverage.png/pdf
Usage: ~/miniforge3/bin/python3 scripts/x10_coverage_figure.py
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
D = REPO / "data" / "results" / "coverage_reference" / "distance_x10_ostia"
CELL, VMAX = 5, 0.5
COL = {"Tara Pacific": "#009E73", "EMO BON": "#D55E00", "Monterey Bay": "#CC79A7", "JGI other sites": "#E69F00"}


def wilson(k, n, z=1.96):
    p = k / n
    c = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return c - h, c + h


def main():
    T = pd.read_csv(D / "tiles.csv")
    cal = pd.read_csv(D / "calibration.csv")
    r = T[T["set"] == "reference"].copy()
    b = T[T["set"] == "Bio-GO-SHIP"]
    p90 = np.percentile(b["d"], 90)
    norm = Normalize(0, VMAX)

    fig = plt.figure(figsize=(7.2, 6.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.3, wspace=0.55)
    ax = fig.add_subplot(gs[0, :])
    base(ax)
    r["ix"] = np.floor((r["lon"] + 180) / CELL).astype(int)
    r["iy"] = np.floor((r["lat"] + 90) / CELL).astype(int)
    g = r.groupby(["ix", "iy"]).agg(n=("d", "size"), share=("beyond_p90", "mean")).reset_index()
    g = g[g["n"] >= 5]
    for row in g.itertuples():
        x0, y0 = row.ix * CELL - 180, row.iy * CELL - 90
        ax.add_patch(plt.Rectangle((x0, y0), CELL, CELL, color=SEQ(norm(min(row.share, VMAX))), lw=0, zorder=1))
    ax.scatter(b["lon"], b["lat"], s=0.8, color="black", lw=0, zorder=3)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=SEQ)
    cb = fig.colorbar(sm, ax=ax, shrink=0.75, pad=0.01, extend="max")
    cb.set_label("Share of tiles beyond the\nBio-GO-SHIP 90th percentile")
    ax.text(0.01, 0.02, f"{CELL}° cells with ≥ 5 tiles (n = {len(g):,}); black: Bio-GO-SHIP tiles", transform=ax.transAxes,
            fontsize=6, color="#555555")  # fmt: skip
    ax.text(-0.06, 1.02, "a", transform=ax.transAxes, fontweight="bold", fontsize=9)

    ax = fig.add_subplot(gs[1, 0])
    labels = ["0-10", "10-25", "25-50", "50-100", "100-300", "300-1k", ">1k"]
    r["cb"] = pd.cut(r["coast_km"], [0, 10, 25, 50, 100, 300, 1000, 5000], labels=labels)
    q = r.groupby("cb", observed=True)["beyond_p90"].agg(["sum", "size"])
    lo, hi = wilson(q["sum"].to_numpy(), q["size"].to_numpy())
    x = np.arange(len(q))
    ax.vlines(x, lo, hi, color="#2f6aad", lw=1.2)
    ax.plot(x, q["sum"] / q["size"], "o-", color="#0b2f61", ms=3.5, lw=1)
    ax.axhline(0.10, color="#888888", lw=0.7, ls="--")
    ax.text(len(q) - 0.5, 0.105, "Bio-GO-SHIP", fontsize=6, color="#666666", ha="right", va="bottom")
    ax.set_xticks(x, q.index, rotation=40)
    ax.set_ylim(0, 0.42)
    ax.set_xlabel("Distance to the coast (km)")
    ax.set_ylabel("Share beyond Bio-GO-SHIP p90")
    ax.text(-0.3, 1.02, "b", transform=ax.transAxes, fontweight="bold", fontsize=9)

    ax = fig.add_subplot(gs[1, 1])
    r = r[r["lat"].abs() <= 70].copy()
    r["band"] = pd.cut(r["lat"].abs(), [0, 23.5, 40, 70], labels=["0-23", "23-40", "40-70"])
    r["hemi"] = np.where(r["lat"] >= 0, "N", "S")
    h = r.pivot_table(index=["hemi", "band"], columns="season", values="beyond_p90", aggfunc="mean", observed=True)[SEASONS]
    order = [("N", "40-70"), ("N", "23-40"), ("N", "0-23"), ("S", "0-23"), ("S", "23-40"), ("S", "40-70")]
    h = h.reindex(order)
    ax.imshow(h.to_numpy(), cmap=SEQ, norm=Normalize(0, 0.25), aspect="auto")
    for i in range(h.shape[0]):
        for j in range(h.shape[1]):
            v = h.iat[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6, color="white" if v > 0.15 else "black")
    ax.set_xticks(range(4), SEASONS)
    ax.set_yticks(range(len(order)), [f"{b_}° {hm}" for hm, b_ in order])
    ax.set_xlabel("Season (calendar months)")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.text(-0.5, 1.02, "c", transform=ax.transAxes, fontweight="bold", fontsize=9)

    ax = fig.add_subplot(gs[1, 2])
    ax.scatter(b["d"], b["err"], s=2, color="#BBBBBB", lw=0, label="Bio-GO-SHIP (held-out cruise)", rasterized=True)
    for s, c in COL.items():
        e = T[T["set"] == s]
        ax.scatter(e["d"], e["err"], s=6, color=c, lw=0, alpha=0.9, label=s)
    ax.plot(cal["d"], cal["expected_err"], color="black", lw=1.2, label="Expected (calibrated)")
    ax.axvline(p90, color="#888888", lw=0.7, ls="--")
    ax.set_yscale("log")
    ax.set_xlim(0, 30)
    ax.set_xlabel("Granite distance to Bio-GO-SHIP")
    ax.set_ylabel("State error (sum of squares)")
    ax.legend(frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2, markerscale=1.5)
    ax.text(-0.3, 1.02, "d", transform=ax.transAxes, fontweight="bold", fontsize=9)

    out = REPO / "figures" / "output"
    for ext in ("png", "pdf"):
        fig.savefig(out / f"x10_coverage.{ext}", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
