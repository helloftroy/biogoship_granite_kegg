#!/usr/bin/env python3
"""R85: NMF community states as the low-dimensional route (R82 with NMF in place of PCA).

PCA axes (R82) carry Granite's KO skill but are hard to name. NMF components are non-negative mixtures of genera, so
each tile is a blend of k community states that can be read off their top genera.

Community input: R82's genus CLR per tile (648 genera + other, technical part removed in-sample, main_model.setup),
turned back into genus shares with a softmax, so the technical removal is the same as for PCA.
Variants:
  kl    NMF, Kullback-Leibler loss, on the shares (topic-model style; abundant genera dominate)
  hel   NMF, Frobenius loss, on the square-root shares (Hellinger; rarer genera count more)
Per fold (one cruise held out; everything fitted on the training tiles only):
  NMF fitted on the training tiles (init nndsvda); held-out tiles projected onto the fitted components (H fixed);
  component rows of H scaled to unit sum, weights W rescaled to match, then W rows normalised to fractions
  (each tile = a mixture of the k states, summing to 1).
  Granite: ridge from 32 Granite PCs to the k fractions (cv penalty, leave-cruise-out inside the training cruises).
  KO map: adjusted KO CLR regressed (OLS) on the observed fractions of the training tiles; applied to the held-out
  tile's observed fractions (oracle) or Granite-predicted fractions (route).
Same fold loop also runs R82's PCA linear route for every k, so the two are matched.
Scored as R80/R82: held-out R2 of the adjusted KO CLR, pooled over 13 folds; R2 / within-tile ceiling (floor 0.1).
Stability: each fold's components matched to the all-tile fit (Hungarian on cosine of H); mean matched cosine.

Outputs (data/results/ko_composition/nmf/):
  nmf_route.csv        per variant and k: medians, pooled, share of ceiling, component R2 from Granite, stability
  nmf_route_ko.csv     per KO R2 for every variant x k (route and oracle), with domain
  nmf_components_<variant>_k<k>.csv   all-tile fit: H (genus share per component), for characterising the states
  nmf_weights_<variant>_k<k>.csv      all-tile fit: W fractions per tile, and LOCO Granite-predicted fractions
  nmf_summary.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/ko_community_nmf.py
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

warnings.filterwarnings("ignore", category=ConvergenceWarning)
SRC = REPO / "data" / "results" / "ko_composition"
OUT = SRC / "nmf"
KS = [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20]
VARIANTS = {"kl": dict(beta_loss="kullback-leibler", solver="mu"), "hel": dict(beta_loss="frobenius", solver="cd")}
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def r2cols(y, p):
    return 1 - ((y - p) ** 2).sum(0) / ((y - y.mean(0)) ** 2).sum(0)


def shares(G):
    p = np.exp(G - G.max(1, keepdims=True))
    return p / p.sum(1, keepdims=True)


def nmf_fit(X, k, v):
    m = NMF(n_components=k, init="nndsvda", max_iter=2000, tol=1e-5, random_state=0, **VARIANTS[v])
    W = m.fit_transform(X)
    return m, W


def norm(W, H):
    s = H.sum(1)
    Hn, Wn = H / s[:, None], W * s[None, :]
    return Wn / np.maximum(Wn.sum(1, keepdims=True), 1e-12), Hn


def ols(xtr, ytr, xte):
    A = np.hstack([np.ones((len(xtr), 1)), xtr])
    beta, *_ = np.linalg.lstsq(A, ytr, rcond=None)
    return np.hstack([np.ones((len(xte), 1)), xte]) @ beta


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, ya, cr = d["kos"], d["ya"], d["cr"]
    mm.TARGETS["genus_comp"] = SRC / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    assert (dg["unit"].index == d["unit"].index).all()
    genera = dg["kos"]
    Gy = dg["ya"]
    P = shares(Gy)
    X = {"kl": P, "hel": np.sqrt(P)}
    say(f"{len(Gy)} tiles, {len(genera)} genus columns, {len(kos)} KOs, {len(np.unique(cr))} cruises")

    # all-tile fits (for characterising the states and for the stability reference)
    ref = {}
    for v in VARIANTS:
        for k in KS:
            m, W = nmf_fit(X[v], k, v)
            Wf, Hn = norm(W, m.components_)
            ref[(v, k)] = (Wf, Hn)
            pd.DataFrame(Hn.T, index=pd.Index(genera, name="genus"), columns=[f"c{i + 1}" for i in range(k)]).to_csv(
                OUT / f"nmf_components_{v}_k{k}.csv", float_format="%.6g")

    keys = [(v, k) for v in VARIANTS for k in KS] + [("pca", k) for k in KS]
    oracle = {key: np.full_like(ya, np.nan) for key in keys}
    route = {key: np.full_like(ya, np.nan) for key in keys}
    wobs = {key: np.full((len(ya), key[1]), np.nan) for key in keys}
    what = {key: np.full((len(ya), key[1]), np.nan) for key in keys}
    stab = {key: [] for key in keys if key[0] != "pca"}
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        cache: dict = {}
        xtr, xte = mm.features_for("granite", d, np.where(tr)[0], np.where(te)[0], cache)
        mu = Gy[tr].mean(0)
        _, _, Vt = np.linalg.svd(Gy[tr] - mu, full_matrices=False)
        Zpca_tr, Zpca_te = (Gy[tr] - mu) @ Vt[: max(KS)].T, (Gy[te] - mu) @ Vt[: max(KS)].T
        Zpca_hat, _ = mm.ridge(xtr, Zpca_tr, xte, "cv", cr[tr])
        for v in VARIANTS:
            for k in KS:
                m, W = nmf_fit(X[v][tr], k, v)
                Wtr, Hn = norm(W, m.components_)
                Wte, _ = norm(m.transform(X[v][te]), m.components_)
                Wh, _ = mm.ridge(xtr, Wtr, xte, "cv", cr[tr])
                # stability: match to the all-tile components
                Hr = ref[(v, k)][1]
                cos = (Hn / np.linalg.norm(Hn, axis=1, keepdims=True)) @ (Hr / np.linalg.norm(Hr, axis=1, keepdims=True)).T
                ri, ci = linear_sum_assignment(-cos)
                stab[(v, k)].append(cos[ri, ci].mean())
                # store weights in the all-tile component order, so per-component R2 pools across folds
                order = np.empty(k, int)
                order[ci] = ri
                wobs[(v, k)][te], what[(v, k)][te] = Wte[:, order], Wh[:, order]
                oracle[(v, k)][te] = ols(Wtr, ya[tr], Wte)
                route[(v, k)][te] = ols(Wtr, ya[tr], Wh)
        for k in KS:
            Ztr, Zte, Zh = Zpca_tr[:, :k], Zpca_te[:, :k], Zpca_hat[:, :k]
            wobs[("pca", k)][te], what[("pca", k)][te] = Zte, Zh
            oracle[("pca", k)][te] = ols(Ztr, ya[tr], Zte)
            route[("pca", k)][te] = ols(Ztr, ya[tr], Zh)
        say(f"  fold {c}: {te.sum()} tiles")

    z = np.load(mm.OUT / "predictions_clr_all_granite_cv.npz", allow_pickle=True)
    assert list(z["ko"]) == list(kos)
    direct = z["predicted"].astype(float)
    ce = pd.read_csv(mm.OUT / "ko_ceiling.csv", index_col="ko")["ceiling"].reindex(kos).clip(lower=0.1).to_numpy()
    r_direct = r2cols(ya, direct)
    dom = pd.read_csv(REPO / "data/results/ko_domain/ko_domain_reads.csv", index_col="ko")["euk_read_share"].reindex(kos)
    domain = np.select([dom > 0.9, dom <= 0.1], ["eukaryotic", "prokaryotic"], "mixed")
    say(f"\nGranite direct: median R2 {np.median(r_direct):.3f}, share of ceiling {np.median(r_direct / ce):.3f}, "
        f"pooled {mm.explained(ya, direct):.2%}")  # fmt: skip

    rows = []
    per_ko = pd.DataFrame({"domain": domain, "r2_direct": r_direct, "ceiling": ce}, index=pd.Index(kos, name="ko"))
    for key in keys:
        v, k = key
        ro, rr = r2cols(ya, oracle[key]), r2cols(ya, route[key])
        comp_r2 = r2cols(wobs[key], what[key])
        row = {"variant": v, "k": k,
               "route_median": np.median(rr), "route_frac": np.median(rr / ce), "route_pooled": mm.explained(ya, route[key]),
               "oracle_median": np.median(ro), "oracle_frac": np.median(ro / ce), "oracle_pooled": mm.explained(ya, oracle[key]),
               "route_minus_direct_median": np.median(rr - r_direct), "route_r_with_direct": np.corrcoef(rr, r_direct)[0, 1],
               "direct_ahead_0.1": int((r_direct - rr >= 0.1).sum()), "route_ahead_0.1": int((rr - r_direct >= 0.1).sum()),
               "comp_r2_min": comp_r2.min(), "comp_r2_median": np.median(comp_r2), "comp_r2_max": comp_r2.max(),
               "comp_r2": " ".join(f"{x:.3f}" for x in comp_r2),
               "stability": np.mean(stab[key]) if key in stab else np.nan}  # fmt: skip
        for g in ("eukaryotic", "mixed", "prokaryotic"):
            msk = domain == g
            row[f"route_frac_{g}"], row[f"oracle_frac_{g}"] = np.median((rr / ce)[msk]), np.median((ro / ce)[msk])
        rows.append(row)
        per_ko[f"r2_route_{v}_k{k}"], per_ko[f"r2_oracle_{v}_k{k}"] = rr, ro
        if v != "pca":
            Wf = ref[key][0]
            cols = [f"c{i + 1}" for i in range(k)]
            pd.concat([pd.DataFrame(Wf, index=d["unit"].index, columns=[f"{c}_all" for c in cols]),
                       pd.DataFrame(wobs[key], index=d["unit"].index, columns=[f"{c}_obs_fold" for c in cols]),
                       pd.DataFrame(what[key], index=d["unit"].index, columns=[f"{c}_granite" for c in cols])],
                      axis=1).assign(cruise=cr).to_csv(OUT / f"nmf_weights_{v}_k{k}.csv", float_format="%.5g")  # fmt: skip
    t = pd.DataFrame(rows)
    t.round(4).to_csv(OUT / "nmf_route.csv", index=False)
    per_ko.round(4).to_csv(OUT / "nmf_route_ko.csv")
    pd.set_option("display.width", 250)
    for v in ("kl", "hel", "pca"):
        say(f"\n{v}: route / oracle (median R2, share of ceiling), route - direct, components' Granite R2 (min/median/max), stability")
        for _, r in t[t["variant"] == v].iterrows():
            say(f"  k {r['k']:2d}: route {r['route_median']:.3f} ({r['route_frac']:.3f}) pooled {r['route_pooled']:.3f} | oracle "
                f"{r['oracle_median']:.3f} ({r['oracle_frac']:.3f}) | route-direct {r['route_minus_direct_median']:+.3f}, r "
                f"{r['route_r_with_direct']:.3f}, direct ahead {r['direct_ahead_0.1']} | comp R2 {r['comp_r2_min']:.2f}/"
                f"{r['comp_r2_median']:.2f}/{r['comp_r2_max']:.2f} | stab {r['stability']:.3f} | frac euk/mixed/prok route "
                f"{r['route_frac_eukaryotic']:.3f}/{r['route_frac_mixed']:.3f}/{r['route_frac_prokaryotic']:.3f}")  # fmt: skip
    (OUT / "nmf_summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
