#!/usr/bin/env python3
"""R89 addendum preview (not a paper figure): Figure 3c histogram in three versions, within-cruise rho with in-situ
phosphate of (a) the gene itself, (b) Granite's held-out prediction error, (c) the residual after species composition.
Input: data/results/pho_case/error_rho.csv (scripts/pho_error.py). Output: figures/output/pho_hist_versions.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False})
G = [("Pho regulon", ["K07636", "K07657", "K02039", "K07659"], "#b35806"), ("pst transport", ["K02040", "K02037", "K02038", "K02036"], "#f1a340"),
     ("urease (ureAB)", ["K14048"], "#1b7837"), ("phnCDE", ["K02041", "K02044", "K02042"], "#777777")]  # fmt: skip
t = pd.read_csv(REPO / "data" / "results" / "pho_case" / "error_rho.csv", index_col="ko")
null = t[t["domain"] == "prokaryotic"]
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
for ax, c, xl, lab in zip(axes, ["rho_raw", "rho_error", "rho_species_insitu"],
                          ["Gene abundance itself", "Satellite model's error\n(observed − Granite-predicted)", "Residual after species composition\n(current version)"], "abc"):  # fmt: skip
    ax.hist(null[c], bins=50, color="#d9d9d9", lw=0)
    top = ax.get_ylim()[1]
    for gi, (gn, k, col) in enumerate(G):
        ax.scatter(t.loc[k, c], [top * (1.55 - 0.12 * gi)] * len(k), s=14, color=col, lw=0, zorder=3, label=gn)
    ax.set_ylim(0, top * 1.65)
    ax.axvline(0, color="#999999", lw=0.5)
    ax.set_xlim(-0.65, 0.45)
    ax.set_xlabel("Within-cruise ρ with in-situ phosphate\n" + xl)
    ax.text(-0.12, 1.02, lab, transform=ax.transAxes, fontsize=10, fontweight="bold")
axes[0].set_ylabel("Prokaryotic KOs")
axes[1].legend(loc="upper right", fontsize=6, frameon=False, handletextpad=0.2)
fig.tight_layout()
fig.savefig(REPO / "figures" / "output" / "pho_hist_versions.png", dpi=300)
