#!/usr/bin/env python3
"""R116/R118 figure (not a paper figure): X10 seasonal reference tiles (rounds 1-3, tiles with SST) against Bio-GO-SHIP,
continuous Granite distance.

d = mean Granite distance to the 5 nearest Bio-GO-SHIP tiles (scripts/coverage_distance.py). Beyond p90 = farther than
the 90th percentile of Bio-GO-SHIP's leave-cruise-out distances (by construction 10% of Bio-GO-SHIP tiles are beyond).
a  Map: share of X10 tiles beyond p90 per 5 deg cell (all seasons; cells with >= 5 tiles). Black: the 1,215 training
   tiles of the 16 cruises (GOMECC4 included again 2026-12-07: it is one of the paper's cruises).
b  Share beyond p90 by distance to the coast (Natural Earth 10 m), with 95% Wilson intervals; dashed = 0.10.
c  d vs state error (sum of squares over the 8 states): Bio-GO-SHIP leave-cruise-out (grey), external sets zero-shot
   (colours); black line = expected error, the isotonic calibration on Bio-GO-SHIP; dashed = p90.
d  Season effect in km (scripts/season_distance.py, R118): median Granite distance between X10 tiles imaged on the same
   day vs their separation, 95% bootstrap band over anchors; horizontal bands: same point in another season, and same
   point, same season, another clear day; ticks mark where each band meets the curve.
Inputs: data/results/coverage_reference/distance_x10_ostia/{tiles.csv, calibration.csv},
        data/results/coverage_reference/season_distance_x10_ostia/{curve.csv, bands.csv, crossing.csv}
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


def season_panel(ax):
    S = REPO / "data" / "results" / "coverage_reference" / "season_distance_x10_ostia"
    c = pd.read_csv(S / "curve.csv").query("lat == 'all'")
    bd = pd.read_csv(S / "bands.csv").query("lat == 'all'").set_index("kind")
    x = pd.read_csv(S / "crossing.csv").query("lat == 'all'").set_index("kind")
    lim = (20, 12000)
    for kind, col, lab in (("same point, other season", "#D55E00", "Same point,\nother season"),
                           ("same point, same season, other day", "#999999", "Same point, same\nseason, other day")):  # fmt: skip
        r = bd.loc[kind]
        ax.axhspan(r["lo"], r["hi"], color=col, alpha=0.25, lw=0)
        ax.axhline(r["median"], color=col, lw=0.9)
        k = x.loc[kind, "km"]
        ax.plot([k, k], [0, r["median"]], color=col, lw=0.7, ls=":")
        ax.text(lim[0] * 1.15, r["median"] + 0.4, lab, fontsize=5.5, color="#333333", va="bottom")
        ax.text(k * 1.08, 1.0, f"{k:,.0f} km", fontsize=5.5, color="#333333", rotation=90, va="bottom")
    ax.fill_between(c["km"], c["lo"], c["hi"], color="#2f6aad", alpha=0.25, lw=0)
    ax.plot(c["km"], c["g"], "o-", color="#0b2f61", ms=3, lw=1)
    ax.text(c["km"].iloc[-1] * 0.75, c["g"].iloc[-1], "Same day", fontsize=5.5, color="#333333", ha="right", va="center")
    ax.set_xscale("log")
    ax.set_xlim(*lim)
    ax.set_xticks([30, 100, 300, 1000, 3000, 10000], ["30", "100", "300", "1k", "3k", "10k"])
    ax.minorticks_off()
    ax.set_ylim(0, 34)
    ax.set_xlabel("Separation on the same day (km)")
    ax.set_ylabel("Median Granite distance")
    ax.text(-0.32, 1.02, "d", transform=ax.transAxes, fontweight="bold", fontsize=9)


def main():
    T = pd.read_csv(D / "tiles.csv")
    cal = pd.read_csv(D / "calibration.csv")
    r = T[T["set"] == "reference"].copy()
    b = T[T["set"] == "Bio-GO-SHIP"]
    p90 = np.percentile(b["d"], 90)
    norm = Normalize(0, VMAX)

    fig = plt.figure(figsize=(7.2, 6.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.3, 1], hspace=0.32, wspace=0.42)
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
    ax.text(-0.32, 1.02, "b", transform=ax.transAxes, fontweight="bold", fontsize=9)

    ax = fig.add_subplot(gs[1, 1])
    ax.scatter(b["d"], b["err"], s=2, color="#BBBBBB", lw=0, label="Bio-GO-SHIP (held-out cruise)", rasterized=True)
    for s, c in COL.items():
        e = T[T["set"] == s]
        ax.scatter(e["d"], e["err"], s=6, color=c, lw=0, alpha=0.9, label=s)
    ax.plot(cal["d"], cal["expected_err"], color="black", lw=1.2, label="Expected (calibrated)")
    ax.axvline(p90, color="#888888", lw=0.7, ls="--")
    ax.set_yscale("log")
    ax.set_xlim(0, 30)
    ax.set_ylim(3e-4, 5)
    ax.set_xlabel("Granite distance to Bio-GO-SHIP")
    ax.set_ylabel("State error (sum of squares)")
    ax.legend(frameon=False, fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handletextpad=0.1,
              markerscale=1.5, columnspacing=0.8, labelspacing=0.3)  # fmt: skip
    ax.text(-0.32, 1.02, "c", transform=ax.transAxes, fontweight="bold", fontsize=9)

    season_panel(fig.add_subplot(gs[1, 2]))

    out = REPO / "figures" / "output"
    for ext in ("png", "pdf"):
        fig.savefig(out / f"x10_coverage.{ext}", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
