#!/usr/bin/env python3
"""R88: variance budget of the five NMF community states (R85), next to the all-KO budget (R63/R71).

Target: the five Hellinger NMF-5 state fractions per sample. Each sample's genus CLR (R80 genus_clr_samples.csv) is
turned into genus shares, square-rooted and projected onto the five states of the all-tile fit (the same fit as
R85: NMF on the technically adjusted tile shares, init nndsvda, random_state 0); fractions sum to 1. The per-sample
fractions are then run through the main-model setup (tile means of samples; platform + read-pair spline removed
in-sample) and a Granite ridge (32 PCs, cv penalty, one cruise held out), as for the KOs.
Budget (sums of squares over tiles and the five states, raw fraction units), as variance_budget_main.py without the
two within-cruise axes:
  explained (held out), platform (upper bound), depth, other cruise offsets, within-tile variability (305 same-tile
  sample pairs, scaled by sum of 1/k), remaining within cruise.

Outputs: data/results/ko_composition/nmf/{state_fractions_samples.csv, variance_budget_nmf5.csv};
figures/output/variance_budget_pair.png/pdf (all KOs and NMF-5 side by side)
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/variance_budget_nmf.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from ko_community_nmf import nmf_fit, norm  # noqa: E402
from variance_budget_main import fit_out  # noqa: E402
from water_mass_test import features  # noqa: E402

SRC = REPO / "data" / "results" / "ko_composition"
OUT = SRC / "nmf"
LABELS = {
    "explained": "Explained by Granite PCs\n(cruise held out)",
    "platform": "Sequencing platform (upper bound)",
    "depth": "Sequencing depth",
    "offsets": "Other cruise offsets (unknown)",
    "W1": "Axis 1 within cruise (eukaryotes vs\nprokaryotes)",
    "W2": "Axis 2 within cruise (phototrophs)",
    "within_tile": "Within-tile variability\n(unpredictable floor)",
    "rest": "Remaining within cruise (unknown)",
}


def shares_sqrt(G):
    p = np.exp(G - G.max(1, keepdims=True))
    return np.sqrt(p / p.sum(1, keepdims=True))


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    mm.TARGETS["genus_comp"] = SRC / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    model, W = nmf_fit(shares_sqrt(dg["ya"]), 5, "hel")
    Wt, H = norm(W, model.components_)
    ref = pd.read_csv(OUT / "nmf_weights_hel_k5.csv", index_col="tile_key")[[f"c{i}_all" for i in range(1, 6)]].to_numpy()
    assert np.abs(Wt - ref).max() < 1e-3, "all-tile fit differs from R85"
    gs = pd.read_csv(SRC / "genus_clr_samples.csv", index_col="sample_key")[dg["kos"]]
    Ws, _ = norm(model.transform(shares_sqrt(gs.to_numpy())), model.components_)
    sf = pd.DataFrame(Ws, index=gs.index, columns=[f"c{i}" for i in range(1, 6)])
    sf.round(6).to_csv(OUT / "state_fractions_samples.csv")
    mm.TARGETS["nmf5"] = OUT / "state_fractions_samples.csv"
    d = mm.setup("nmf5", fs, ks)
    y, ya, cr, unit, rows = d["y"], d["ya"], d["cr"], d["unit"], d["rows"]
    pred, _ = mm.loco(d, ya, [("granite", "cv")])
    pred = pred[("granite", "cv")]
    r2 = 1 - ((ya - pred) ** 2).sum(0) / ((ya - ya.mean(0)) ** 2).sum(0)
    print("held-out R2 per state (adjusted, sample-projected):", dict(zip(sf.columns, np.round(r2, 3))))
    yc = y - y.mean(0)
    pf = fit_out(yc, np.hstack([np.ones((len(y), 1)), d["plat"].astype(float)[:, None]]))
    res = ya - pred
    cm = pd.DataFrame(res).groupby(cr).transform("mean").to_numpy()
    left = res - cm
    members = rows.groupby("tile_key")["sample_id"].agg(list).reindex(unit.index)
    diffs = []
    for samples in members[members.str.len() >= 2]:
        v = sf.reindex([x for x in samples if x in sf.index]).to_numpy()
        diffs += [v[i] - v[j] for i in range(len(v)) for j in range(i + 1, len(v))]
    sigma2 = (np.array(diffs) ** 2).mean(0) / 2
    ss = lambda m: (m**2).sum()  # noqa: E731
    tot = ss(yc)
    b = {"explained": ss(ya - ya.mean(0)) - ss(res), "platform": ss(pf), "depth": ss(d["tech"]) - ss(pf), "offsets": ss(cm)}
    noise = sigma2.sum() * (1 / d["k"]).sum()
    b["within_tile"] = min(noise, ss(left))
    b["rest"] = ss(left) - b["within_tile"]
    t = pd.Series(b) / tot
    nontech = 1 - t["platform"] - t["depth"]
    out = pd.DataFrame({"raw": t, "label": [LABELS[k] for k in t.index]})
    out.round(5).to_csv(OUT / "variance_budget_nmf5.csv")
    print((t * 100).round(2).to_string())
    print(f"sum {t.sum():.6f}; pairs {len(diffs)}; explained share of non-technical {t['explained'] / nontech:.4f}; "
          f"of non-technical minus within-tile {t['explained'] / (nontech - t['within_tile']):.4f}")  # fmt: skip
    ko = pd.read_csv(mm.OUT / "variance_budget.csv", index_col=0)
    kn = 1 - ko.loc["platform", "raw"] - ko.loc["depth", "raw"]
    print(f"all KOs: explained {ko.loc['explained', 'raw']:.4f}; of non-technical {ko.loc['explained', 'raw'] / kn:.4f}; "
          f"of non-technical minus within-tile {ko.loc['explained', 'raw'] / (kn - ko.loc['within_tile', 'raw']):.4f}")  # fmt: skip
    figure(ko["raw"], t)


def figure(ko, nm):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42})  # fmt: skip
    kind = {"explained": ("#0072B2", None), "platform": ("#E69F00", None), "depth": ("#E69F00", None),
            "offsets": ("#BBBBBB", "////"), "W1": ("#009E73", None), "W2": ("#009E73", "...."),
            "within_tile": ("#555555", None), "rest": ("#BBBBBB", "////")}  # fmt: skip
    order = ["explained", "platform", "depth", "offsets", "W1", "W2", "within_tile", "rest"]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True, gridspec_kw={"wspace": 0.08})
    for ax, b, xl in ((axs[0], ko, "All 3,933 KOs: share of CLR variance (%)"), (axs[1], nm, "Five community states: share of variance (%)")):
        left = 0.0
        for i, k in enumerate(order):
            if k not in b.index:
                continue
            v = b[k] * 100
            col, hatch = kind[k]
            ax.barh(i, v, left=left, height=0.62, color=col if hatch is None else "white", edgecolor=col, hatch=hatch, linewidth=0.8)
            if left + v > 88:
                ax.text(left - 0.8, i, f"{v:.1f}%", va="center", ha="right", fontsize=6.5)
            else:
                ax.text(left + v + 0.8, i, f"{v:.1f}%", va="center", fontsize=6.5)
            left += v
        ax.set_xlim(0, 100)
        ax.set_xlabel(xl, fontsize=7.5)
    axs[0].set_yticks(range(len(order)))
    axs[0].set_yticklabels([LABELS[k] for k in order], fontsize=7)
    axs[0].invert_yaxis()
    axs[1].text(72, 4.5, "not split\n(five columns)", ha="center", va="center", fontsize=6.5, color="#888888")
    axs[1].legend(handles=[Patch(facecolor="#0072B2", label="Model"), Patch(facecolor="#E69F00", label="Technical"),
                           Patch(facecolor="#009E73", label="Biology"), Patch(facecolor="#555555", label="Within-tile floor"),
                           Patch(facecolor="white", edgecolor="#BBBBBB", hatch="////", label="Unknown")],
                  frameon=False, fontsize=6.5, loc="center left", bbox_to_anchor=(0.0, 0.36))  # fmt: skip
    for ax, lab in zip(axs, "ab"):
        ax.text(-0.02 if lab == "b" else -0.05, 1.02, lab, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.subplots_adjust(left=0.24, right=0.98, bottom=0.16, top=0.92)
    for suf in ("png", "pdf"):
        fig.savefig(mm.FIG / f"variance_budget_pair.{suf}", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
