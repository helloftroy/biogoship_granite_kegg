#!/usr/bin/env python3
"""Held-out tile predictions of every core KO via the community-state route (Granite PCs -> five NMF state fractions,
hel k = 5 -> KO), as in scripts/ko_community_nmf.py, saved per tile for transect plots (Figure 1, RESULTS.md R101
addendum part 3). Checks the per-KO R2 against nmf_route_ko.csv (r2_route_hel_k5).

Output: data/results/main_model/predictions_clr_all_route_cv.npz (predicted, observed, ko, cruise; same layout as
        predictions_clr_all_granite_cv.npz)
Usage:  OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/route_predictions.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from ko_community_nmf import SRC, nmf_fit, norm, ols, shares  # noqa: E402
from water_mass_test import features  # noqa: E402

K, V = 5, "hel"


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, ya, cr = d["kos"], d["ya"], d["cr"]
    mm.TARGETS["genus_comp"] = SRC / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    assert (dg["unit"].index == d["unit"].index).all()
    X = np.sqrt(shares(dg["ya"]))
    pred = np.full_like(ya, np.nan)
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        xtr, xte = mm.features_for("granite", d, np.where(tr)[0], np.where(te)[0], {})
        m, W = nmf_fit(X[tr], K, V)
        Wtr, _ = norm(W, m.components_)
        Wh, _ = mm.ridge(xtr, Wtr, xte, "cv", cr[tr])
        pred[te] = ols(Wtr, ya[tr], Wh)
        print(f"  fold {c}", flush=True)
    r2 = 1 - ((ya - pred) ** 2).sum(0) / ((ya - ya.mean(0)) ** 2).sum(0)
    ref = pd.read_csv(SRC / "nmf" / "nmf_route_ko.csv", index_col="ko")["r2_route_hel_k5"].reindex(kos).to_numpy()
    print(f"check vs nmf_route_ko: max |diff| {np.abs(r2 - ref).max():.4f}, r {np.corrcoef(r2, ref)[0, 1]:.5f}")
    np.savez_compressed(mm.OUT / "predictions_clr_all_route_cv.npz", predicted=pred.astype(np.float32),
                        observed=ya.astype(np.float32), ko=np.array(kos), cruise=cr)  # fmt: skip


if __name__ == "__main__":
    main()
