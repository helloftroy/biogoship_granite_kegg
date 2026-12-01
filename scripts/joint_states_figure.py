#!/usr/bin/env python3
"""Figure: the joint community states (R93/R95) across datasets.

a  per dataset, one bar of total composition: the share the eight joint states reproduce (1 - mean Hellinger residual),
   split by each state's mean fraction, and the share they do not reproduce (grey)
b  sample locations: Bio-GO-SHIP tiles and the external datasets
(c, Granite skill per state and dataset, to come once the transfer analysis is settled)

Inputs: data/results/joint_nmf/{dataset_summary.csv, map_points.csv} (scripts/joint_states_summary.py)
Outputs: figures/output/joint_states.png / .pdf
Usage: ~/miniforge3/bin/python3 scripts/joint_states_figure.py
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "figures")]
from make_cruise_line import LAND_FILL, land_rings  # noqa: E402

RES = REPO / "data" / "results" / "joint_nmf"
OUT = REPO / "figures" / "output"
INK, MUTED, GREY = "#222222", "#666666", "#c9c8c3"
# the five Bio-GO-SHIP states (colours as community_states), then the three new coastal states
STATES = [("c4", "Tropical surface", "#D55E00"), ("c5", "Prochlorococcus", "#E69F00"), ("c1", "Oligotrophic gyre", "#CC79A7"),
          ("c3", "?", "#56B4E9"), ("c2", "Cold productive", "#0072B2"), ("c7", "Coastal Synechococcus / Ostreococcus", "#009E73"),
          ("c6", "European coastal", "#AA9A1E"), ("c8", "Upwelling Roseobacter", "#8C510A")]  # fmt: skip
DATASETS = [("Bio-GO-SHIP", "Bio-GO-SHIP"), ("Tara Pacific", "Tara Pacific"), ("EMO BON", "EMO BON"),
            ("Monterey Bay", "JGI Monterey Bay"), ("JGI other sites", "JGI other sites")]  # fmt: skip
# map markers per dataset: shape, size, colour (dataset identity; shapes keep them apart from the state colours in a)
MARK = {"Tara Pacific": ("^", 9, "#6A3D9A"), "EMO BON": ("s", 8, "#E31A1C"), "Monterey Bay": ("*", 45, "#1A1A1A"),
        "JGI other sites": ("D", 9, "#1F78B4")}  # fmt: skip


def main():
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    ds = pd.read_csv(RES / "dataset_summary.csv").set_index("dataset")
    pts = pd.read_csv(RES / "map_points.csv")
    fig = plt.figure(figsize=(7.2, 2.9))
    a = fig.add_axes([0.14, 0.30, 0.37, 0.62])
    b = fig.add_axes([0.56, 0.18, 0.43, 0.76])

    # a: composition bars
    for i, (key, lab) in enumerate(DATASETS):
        y = len(DATASETS) - 1 - i
        r = ds.loc[key]
        cap = r["captured_k8"]
        left = 0.0
        for c, _, col in STATES:
            w = cap * r[f"frac_{c}"]
            a.barh(y, w, left=left, height=0.62, color=col, edgecolor="white", lw=0.6)
            left += w
        a.barh(y, 1 - cap, left=left, height=0.62, color=GREY, edgecolor="white", lw=0.6)
        a.text(1.015, y, f"{100 * (1 - cap):.0f}%", va="center", ha="left", fontsize=7, color=MUTED)
        a.text(-0.02, y, f"{lab}\n", va="center", ha="right", fontsize=7.5, color=INK)
        a.text(-0.02, y - 0.17, f"n = {int(r['rows']):,}", va="center", ha="right", fontsize=6.5, color=MUTED)
    a.text(1.015, len(DATASETS) - 0.45, "not\ncaptured", va="bottom", ha="left", fontsize=6.5, color=MUTED, linespacing=0.95)
    a.set_xlim(0, 1)
    a.set_ylim(-0.5, len(DATASETS) - 0.2)
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    a.set_xticks([0, 0.25, 0.5, 0.75, 1])
    a.set_xticklabels(["0", "25", "50", "75", "100"])
    a.set_xlabel("Share of community composition (%)", fontsize=7.5)
    a.tick_params(labelsize=7)
    handles = [plt.Rectangle((0, 0), 1, 1, color=col) for _, _, col in STATES] + [plt.Rectangle((0, 0), 1, 1, color=GREY)]
    labels = [n for _, n, _ in STATES] + ["Not captured by the 8 states"]
    fig.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.005, -0.005), ncol=3, fontsize=6.5, frameon=False,
               handlelength=1.0, handleheight=0.9, columnspacing=0.9, handletextpad=0.4)  # fmt: skip
    fig.text(0.005, 0.95, "a", fontsize=10, fontweight="bold")

    # b: map
    for ring in land_rings():
        b.fill(ring[:, 0], ring[:, 1], color=LAND_FILL, lw=0)
    g = pts[pts["dataset"] == "Bio-GO-SHIP"]
    b.scatter(g["lon"], g["lat"], s=1.5, color="#a9a8a3", lw=0, label="Bio-GO-SHIP (training)", zorder=2)
    for key, (mk, s, col) in MARK.items():
        g = pts[pts["dataset"] == key].drop_duplicates(["lat", "lon"])
        lab = dict(DATASETS)[key]
        b.scatter(g["lon"], g["lat"], s=s, marker=mk, facecolor=col, edgecolor="white", lw=0.3, alpha=0.9, label=lab, zorder=3)
    b.set_xlim(-180, 180)
    b.set_ylim(-75, 85)
    b.set_aspect("equal")
    b.set_xticks([])
    b.set_yticks([])
    for sp in b.spines.values():
        sp.set_visible(False)
    b.legend(loc="lower left", bbox_to_anchor=(0.0, -0.2), ncol=3, fontsize=6.5, frameon=False, handletextpad=0.2, columnspacing=0.8,
             markerscale=1.0)  # fmt: skip
    fig.text(0.545, 0.95, "b", fontsize=10, fontweight="bold")
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig4_external_datasets.{ext}", dpi=300)
    print(f"wrote {OUT / 'joint_states.png'}")


if __name__ == "__main__":
    main()
