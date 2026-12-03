#!/usr/bin/env python3
"""Coverage project: domain classifier, Bio-GO-SHIP tiles vs ocean reference tiles (needs CLUSTER.md X8).

The classifier learns to tell the 1,215 Bio-GO-SHIP tiles from the clear ocean reference tiles (area-weighted with the
cloud weights of scripts/coverage_reference.py). Its probability for a tile is a coverage score: P(Bio-GO-SHIP | x)
near 0 means water unlike anything sampled. Unlike the error classifier (R108) it needs no error labels, so it can be
mapped everywhere.

Inputs x, two spaces: raw32 (the 32 Granite PCs, Bio-GO-SHIP scaler + PCA as in R106) and bio (the 8 predicted state
fractions from the all-Bio-GO-SHIP state ridge).
Classifiers: logistic regression (linear), logistic on the PCs plus their squares (quadratic: can enclose a region),
and histogram gradient boosting (max_depth 3, 200 iterations, learning rate 0.05). Class weights make the Bio-GO-SHIP
total equal the reference total (prior 0.5), so the score reads as a density ratio:
  coverage = P / (1 - P) = density of Bio-GO-SHIP tiles / area density of the ocean at x.
Out of fold: 5 group folds (group = Bio-GO-SHIP cruise or reference anchor), so every Bio-GO-SHIP and reference tile
is scored by a model that did not see its cruise / anchor. External tiles are scored by the model fitted on all tiles.

Checks:
  domain AUC (out of fold): how separable sampled and ocean-wide tiles are.
  Bio-GO-SHIP: within-cruise Spearman rho of -logit(P) (out of fold) vs leave-cruise-out state RMSE (R106).
  External sets: per set and pooled, Spearman rho and AUC for high error (R108 thresholds: Bio-GO-SHIP 75th pct of the
  same error version) of -logit(P), raw and offset-removed errors (R107); compared with d_bio (R106).
  Area share of the ocean with coverage below 0.1 / 0.01 (cloud-weighted reference tiles).

Outputs: data/results/coverage_reference/<set>/domain_{scores.csv, external.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_domain.py [--set ocean_reference] [--root DIR]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import sst_variant as sv  # noqa: E402
from coverage_reference import EXT, bgs_setup, cloud_weights, load_reference  # noqa: E402

LOG: list = []
SQ = FunctionTransformer(lambda a: np.hstack([a, a**2]))
MODELS = {
    "logistic": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)),
    "quadratic": lambda: make_pipeline(StandardScaler(), SQ, StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)),
    "boosting": lambda: HistGradientBoostingClassifier(max_depth=3, max_iter=200, learning_rate=0.05, random_state=0),
}


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def fit(model, X, y, w):
    m = MODELS[model]()
    kw = {f"{m.steps[-1][0]}__sample_weight": w} if hasattr(m, "steps") else {"sample_weight": w}
    return m.fit(X, y, **kw)


def neglogit(p):
    p = np.clip(p, 1e-6, 1 - 1e-6)
    return -np.log(p / (1 - p))


def auc(y, s):
    return roc_auc_score(y, s) if min(y.sum(), (~y).sum()) >= 3 else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="ocean_reference")
    ap.add_argument("--root", type=Path, default=EXT)
    a = ap.parse_args()
    out = REPO / "data" / "results" / "coverage_reference" / (a.set + sv.SUFFIX)
    out.mkdir(parents=True, exist_ok=True)

    B = bgs_setup()
    P, x, _ = load_reference(a.root, a.set, B["feat"], B["bio_off"])
    P, _ = cloud_weights(P)
    c = P["clear"].to_numpy()
    xm, Bc = B["bio_off"]
    nb, nr = len(B["xb"]), int(c.sum())
    wr = P.loc[c, "w"].to_numpy()
    w = np.r_[np.full(nb, wr.sum() / nb), wr]  # equal class totals
    y = np.r_[np.ones(nb, bool), np.zeros(nr, bool)]
    groups = np.r_[["BGS " + str(v) for v in B["cr"]], ["REF " + str(v) for v in P.loc[c, "anchor"]]]
    spaces = {"raw32": (B["xb"], x[c]), "bio": (B["bio"], (x[c] - xm) @ Bc)}

    # external rows, same order as data/results/coverage/tile_distance_error_offset.csv (R107)
    xe = np.vstack([fs.load_set(st, lab, B["kos"], B["feat"], B["W8"])["x"] for st, lab in fs.SETS.items()])
    R = pd.read_csv(REPO / "data" / "results" / ("coverage" + sv.SUFFIX) / "tile_distance_error_offset.csv")
    Rb, Re = R[R["set"] == "Bio-GO-SHIP"].reset_index(drop=True), R[R["set"] != "Bio-GO-SHIP"].reset_index(drop=True)
    assert len(Re) == len(xe) and len(Rb) == nb
    ext_space = {"raw32": xe, "bio": (xe - xm) @ Bc}

    scores = P.loc[c, ["sample_id", "anchor", "lat", "lon", "day", "w"]].reset_index(drop=True)
    E = Re[["set", "group", "d_bio", "rmse_states", "rmse_states_off", "err_ko", "err_ko_off"]].copy()
    rows = []
    for sp, (xb_, xr_) in spaces.items():
        X = np.vstack([xb_, xr_]).astype(float)
        for mdl in MODELS:
            oof = np.zeros(len(X))
            for tr, te in GroupKFold(n_splits=5).split(X, y, groups):
                oof[te] = fit(mdl, X[tr], y[tr], w[tr]).predict_proba(X[te])[:, 1]
            full = fit(mdl, X, y, w)
            pe = full.predict_proba(ext_space[sp].astype(float))[:, 1]
            k = f"{sp}_{mdl}"
            scores[f"p_{k}"] = oof[nb:]
            E[f"novelty_{k}"] = neglogit(pe)
            cov = oof[nb:] / (1 - oof[nb:])
            r = {"space": sp, "model": mdl, "domain_auc_oof": roc_auc_score(y, oof, sample_weight=w),
                 "area_cov_lt_0.1": wr[cov < 0.1].sum() / wr.sum(), "area_cov_lt_0.01": wr[cov < 0.01].sum() / wr.sum()}  # fmt: skip
            nov_b = neglogit(oof[:nb])
            within = [spearmanr(nov_b[B["cr"] == g], B["rmse"][B["cr"] == g])[0] for g in np.unique(B["cr"]) if (B["cr"] == g).sum() >= 10]
            r["bgs_within_cruise_rho_rmse"] = np.median(within)
            r["bgs_pooled_rho_rmse"] = spearmanr(nov_b, B["rmse"])[0]
            for err in ("rmse_states", "rmse_states_off", "err_ko", "err_ko_off"):
                thr = np.percentile(Rb[err].dropna(), 75)
                ok = E[err].notna().to_numpy()
                hi = (E[err] > thr).to_numpy()
                r[f"ext_rho_{err}"] = spearmanr(E.loc[ok, f"novelty_{k}"], E.loc[ok, err])[0]
                r[f"ext_auc_{err}"] = auc(hi[ok], E.loc[ok, f"novelty_{k}"].to_numpy())
                r[f"ext_auc_{err}_dbio"] = auc(hi[ok], E.loc[ok, "d_bio"].to_numpy())
                for s in E["set"].unique():
                    m_ = ok & (E["set"] == s).to_numpy()
                    r[f"rho_{s}_{err}"] = spearmanr(E.loc[m_, f"novelty_{k}"], E.loc[m_, err])[0]
            r.update({f"median_novelty_{s}": E.loc[E["set"] == s, f"novelty_{k}"].median() for s in E["set"].unique()})
            r["median_novelty_reference"] = np.median(neglogit(oof[nb:]))
            r["median_novelty_bgs_oof"] = np.median(nov_b)
            rows.append(r)
    T = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 60)
    say(f"Domain classifier, {a.set}: {nb} Bio-GO-SHIP vs {nr} clear reference tiles (cloud-weighted; class totals equal)")
    say(T[["space", "model", "domain_auc_oof", "area_cov_lt_0.1", "area_cov_lt_0.01", "bgs_within_cruise_rho_rmse",
           "bgs_pooled_rho_rmse"]].round(3).to_string(index=False))  # fmt: skip
    say("\nNovelty = -logit P(Bio-GO-SHIP); median per group:")
    say(T[["space", "model", *[k for k in T if k.startswith("median_novelty")]]].round(2).to_string(index=False))
    say("\nExternal rows pooled: Spearman rho of novelty vs error, and AUC for high error (novelty | d_bio):")
    for err in ("rmse_states", "rmse_states_off", "err_ko", "err_ko_off"):
        say(f"  {err}: " + "; ".join(f"{r.space}/{r.model} rho {r[f'ext_rho_{err}']:.3f} AUC {r[f'ext_auc_{err}']:.3f}"
                                    for _, r in T.iterrows()) + f" | d_bio AUC {T[f'ext_auc_{err}_dbio'].iloc[0]:.3f}")  # fmt: skip
    say("\nWithin external set, Spearman rho of novelty vs error:")
    say(T[["space", "model", *[k for k in T if k.startswith("rho_")]]].round(2).T.to_string())
    T.round(4).to_csv(out / "domain_models.csv", index=False)
    scores.round(5).to_csv(out / "domain_scores.csv", index=False)
    E.round(5).to_csv(out / "domain_external.csv", index=False)
    (out / "domain_summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
