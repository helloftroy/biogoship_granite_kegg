#!/usr/bin/env python3
"""Held-out abundance R2 of the 5,808 patchy KOs where present (R69/R70 hurdle set) from in-situ temperature (spline)
and raw satellite values (16 OLCI band means + SST, quantile-normalised splines), for Figure 1 (RESULTS.md R101 addendum, Figure 1 redo).

Same design as the patchy Granite-direct and NMF-route abundance scores (scripts/hurdle_kos.py, scripts/nmf_figure.py):
tiles where the KO is present (>= 30 tiles), technical variance (platform + depth spline) removed in-sample, each
cruise held out in turn, R2 pooled over held-out predictions. Feature blocks are those of the main model
(scripts/main_model.py features_for: "temp" = T~, "sat" = S~, "granite" = 32 PCs), fitted per held-out cruise on all
1,215 training tiles; the ridge penalty is chosen per KO and fold by generalised cross-validation (RidgeCV, the
ALPHAS grid). Granite PCs are rescored the same way as a check against abund_r2 of hurdle_all.csv.

Output: data/results/hurdle/patchy_inputs.csv (ko, r2_temp, r2_sat, r2_granite_gcv, n_present)
Usage:  OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/patchy_inputs.py
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from screen_ko_predictability import ALPHAS  # noqa: E402
from water_mass_test import features  # noqa: E402

HD = REPO / "data" / "results" / "hurdle"
BX = REPO / "data" / "results" / "benchmark_export"
MODELS = ("temp", "sat", "granite")


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    u, cr_main = d["unit"], d["cr"]
    tp = pd.read_csv(HD / "presence_tile.csv.gz", index_col=0)
    ta = pd.read_csv(HD / "abundance_tile.csv.gz", index_col=0).reindex(tp.index)[tp.columns]
    tiles = pd.read_csv(BX / "tiles.csv", index_col="tile_key").loc[tp.index]
    tile_of = d["rows"].drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    pos = pd.Series(np.arange(len(u)), index=u.index)
    mt = tiles["sample_keys"].str.split(";").explode().map(tile_of).dropna().groupby(level=0)
    assert (mt.nunique() == 1).all()
    hpos = pos[mt.first().reindex(tp.index)].to_numpy()
    cr = tiles["cruise"].to_numpy()
    assert (cr == cr_main[hpos]).all()
    plat = (tiles["platform_group"] == "NovaSeq 6000 group").to_numpy()
    logd = pd.read_csv(HD / "tile_depth.csv", index_col=0)["log10_read_pairs"].reindex(tp.index).to_numpy()
    T = np.hstack([np.ones((len(tp), 1)), plat[:, None].astype(float), SplineTransformer(n_knots=8, degree=3).fit_transform(logd[:, None])])

    # per held-out cruise: feature matrix for every main tile (train rows from the training fit, test rows transformed)
    F = {m: {} for m in MODELS}
    for c in np.unique(cr_main):
        te, tr = np.where(cr_main == c)[0], np.where(cr_main != c)[0]
        cache: dict = {}
        for m in MODELS:
            xtr, xte = mm.features_for(m, d, tr, te, cache)
            full = np.empty((len(u), xtr.shape[1]))
            full[tr], full[te] = xtr, xte
            F[m][c] = full
    yP, yA = tp.to_numpy().astype(float), ta.to_numpy()
    out, t0 = [], time.time()
    for j, k in enumerate(tp.columns):
        msk = (yP[:, j] == 1) & ~np.isnan(yA[:, j])
        r = {"ko": k, "n_present": int(msk.sum())}
        if msk.sum() >= 30:
            Xm = T[msk]
            beta, *_ = np.linalg.lstsq(Xm, yA[msk, j], rcond=None)
            y = yA[msk, j] - (Xm @ beta - yA[msk, j].mean())
            crm, hp = cr[msk], hpos[msk]
            for m in MODELS:
                p = np.full(msk.sum(), np.nan)
                for c in np.unique(crm):
                    te, tr = crm == c, crm != c
                    X = F[m][c]
                    p[te] = RidgeCV(alphas=ALPHAS).fit(X[hp[tr]], y[tr]).predict(X[hp[te]])
                r[f"r2_{m}"] = 1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum()
        out.append(r)
        if j % 500 == 0:
            print(f"  {j}/{yP.shape[1]} {time.time() - t0:.0f} s", flush=True)
    o = pd.DataFrame(out).set_index("ko").rename(columns={"r2_granite": "r2_granite_gcv", "r2_sat": "r2_sat"})
    o.round(4).to_csv(HD / "patchy_inputs.csv")
    h = pd.read_csv(HD / "hurdle_all.csv", index_col="ko")["abund_r2"]
    j = o.join(h).dropna()
    print(o.describe().round(3).T.to_string())
    print(f"Granite GCV vs hurdle abund_r2: r {np.corrcoef(j['r2_granite_gcv'], j['abund_r2'])[0, 1]:.3f}, "
          f"median {j['r2_granite_gcv'].median():.3f} vs {j['abund_r2'].median():.3f}")


if __name__ == "__main__":
    main()
