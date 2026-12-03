#!/usr/bin/env python3
"""Figure for R113 (scripts/granite_cluster_check.py): Granite space structure and where the sampled sets sit.
a  PC1 vs PC2 of the Granite space (fitted on the clear X8 reference tiles): reference tiles (grey), Bio-GO-SHIP,
   external sets.
b  Silhouette of k-means vs k: reference tiles and a Gaussian null with the same covariance.
c  Per reference cluster (k = 30): under-sampling ratio (area share / Bio-GO-SHIP share) vs median Bio-GO-SHIP
   leave-cruise-out state error; point size = area share.
Output: figures/output/granite_clusters.png/pdf
Usage: ~/miniforge3/bin/python3 scripts/granite_cluster_figure.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
D = REPO / "data" / "results" / "coverage_reference" / "granite_clusters_ostia"
OUT = REPO / "figures" / "output"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})  # fmt: skip
COL = {"Bio-GO-SHIP": "#0072B2", "Tara Pacific": "#009E73", "EMO BON": "#D55E00", "Monterey Bay": "#CC79A7", "JGI other sites": "#E69F00"}


def main():
    T = pd.read_csv(D / "tiles.csv")
    K = pd.read_csv(D / "k_scan.csv")
    C = pd.read_csv(D / "clusters_k30.csv")
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw={"width_ratios": [1.2, 1, 1]})

    a = ax[0]
    r = T[T["set"] == "reference"]
    a.scatter(r["pc1"], r["pc2"], s=3, c="#BBBBBB", lw=0, label="X8 reference (clear)", rasterized=True)
    for s, c in COL.items():
        m = T["set"] == s
        a.scatter(T.loc[m, "pc1"], T.loc[m, "pc2"], s=3 if s == "Bio-GO-SHIP" else 8, c=c, lw=0, alpha=0.6 if s == "Bio-GO-SHIP" else 0.9,
                  label=f"{s} ({m.sum()})", rasterized=True)  # fmt: skip
    a.set_xlabel("Granite PC1 (34%)")
    a.set_ylabel("Granite PC2 (20%)")
    a.legend(frameon=False, fontsize=6, markerscale=2, loc="upper left", bbox_to_anchor=(0, 1.32), ncol=2, handletextpad=0.2)

    b = ax[1]
    b.plot(K["k"], K["silhouette"], "-o", ms=2.5, lw=1.2, c="#333333", label="Reference tiles")
    b.plot(K["k"], K["silhouette_null"], "-o", ms=2.5, lw=1.2, c="#AAAAAA", label="Gaussian null")
    b.set_xlabel("k (k-means clusters)")
    b.set_ylabel("Silhouette")
    b.set_ylim(0, 0.4)
    b.legend(frameon=False, fontsize=6, loc="upper right")

    c = ax[2]
    ok = C["n_Bio-GO-SHIP"] >= 5
    c.scatter(C.loc[ok, "ratio"], C.loc[ok, "med_err_Bio-GO-SHIP"], s=C.loc[ok, "area_share"] * 800, c="#0072B2", alpha=0.6, lw=0)
    c.set_xscale("log", base=2)
    c.set_yscale("log")
    c.axvline(1, c="#999999", lw=0.6, ls=":")
    c.set_xlabel("Under-sampling ratio (area / BGS share)")
    c.set_ylabel("Median BGS LCO state error")
    for i, x in enumerate("abc"):
        ax[i].text(-0.28, 1.02, x, transform=ax[i].transAxes, fontweight="bold", fontsize=9)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"granite_clusters.{ext}", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
