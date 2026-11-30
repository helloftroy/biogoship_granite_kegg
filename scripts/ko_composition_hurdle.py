#!/usr/bin/env python3
"""R81: composition-weighted taxonomy test (R80) for the patchy (hurdle) KOs, so core and patchy KOs can share one figure.

Same gene content per genus as R80 (level 6, genera in >= 50% of libraries + "other genera", training cruises only,
fold by fold; reads without a genus are the residual). The taxonomy expectation for KO k in sample s is
x_k(s) = log(sum_g f_kg pi_g(s)) - mean over the 3,933 core KOs of the same, the scale of the hurdle abundance target
(log share minus the mean log share of the core KOs).

Hurdle data as R75 (data/results/hurdle/): 5,808 KOs present in 20-90% of the 1,111 benchmark tiles; rarefied presence
(share >= 1e-6 in a sample, tile = majority of its kept samples); abundance where present (tile mean over present
samples). Folds: one cruise held out.
  presence    within-cruise AUC (cruise-size weighted, as hurdle_kos.scores) of the tile score: x averaged over the
              tile's kept samples (oracle, observed genus composition) or x from the tile's Granite-predicted genus
              composition (route). Ranking only, no calibration, no technical term. Compared with Granite alone,
              Granite + technical (base) and technical alone (hurdle_all.csv / base_all.csv).
  abundance   on the tiles where the KO is present: technical part (platform + 8-knot spline of log10 read pairs)
              removed in-sample from target and x; one linear calibration per KO on the training tiles (observed
              composition), applied to the held-out tiles (oracle: observed, route: predicted composition). Pooled R2,
              compared with the hurdle Granite abundance R2 (abund_r2).
  ceiling     abundance where present: 1 - within-tile variance / non-technical variance, from pairs of samples in a
              tile where the KO is present in both (as module_predictability.py).
Domain: read-based eukaryotic share (ko_domain_reads.csv; > 0.9 eukaryotic, <= 0.1 prokaryotic), as R75.

Outputs: data/results/ko_composition/hurdle_composition.csv, hurdle_summary.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/ko_composition_hurdle.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import ko_composition as kcomp  # noqa: E402
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

HD = REPO / "data" / "results" / "hurdle"
BX = REPO / "data" / "results" / "benchmark_export"
OUT = REPO / "data" / "results" / "ko_composition"
G_RARE = 1e6
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def within_auc(y, p, cr):
    w = [(roc_auc_score(y[cr == c], p[cr == c]), (cr == c).sum()) for c in np.unique(cr) if 0 < y[cr == c].mean() < 1]
    return np.average([a for a, _ in w], weights=[n for _, n in w]) if w else np.nan


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    core = list(d["kos"])
    tp = pd.read_csv(HD / "presence_tile.csv.gz", index_col=0)
    ta = pd.read_csv(HD / "abundance_tile.csv.gz", index_col=0)
    patchy = [k for k in tp.columns if k not in set(core)]
    kos = core + patchy
    say(f"hurdle KOs {tp.shape[1]:,} ({tp.shape[1] - len(patchy)} also core); tiles {len(tp):,}")
    cache = OUT / "hurdle_build.pkl"
    if cache.exists():
        b = pd.read_pickle(cache)
        assert b["kos"] == kos
    else:
        b = kcomp.build(d, kos)
        b["kos"] = kos
        pd.to_pickle(b, cache)
    genera, samples = b["genera"], b["samples"]
    nc = len(core)
    say(f"samples {len(samples):,}; genus carriers {len(genera)}")

    # Granite-predicted genus composition, as R80 (same genus set)
    gpath = OUT / "genus_clr_samples.csv"
    assert list(pd.read_csv(gpath, nrows=0).columns[1:]) == genera, "genus set differs from the R80 run"
    mm.TARGETS["genus_comp"] = gpath
    dg = mm.setup("genus_comp", fs, ks)
    pg, _ = mm.loco(dg, dg["ya"], [("granite", "cv")])
    pg = pg[("granite", "cv")]
    pi_hat = np.exp(pg - pg.max(1, keepdims=True))
    pi_hat /= pi_hat.sum(1, keepdims=True)
    main_tile_of = d["rows"].drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    main_pos = pd.Series(np.arange(len(d["unit"])), index=d["unit"].index)
    pi_obs = b["G"] / b["G"].sum(1, keepdims=True)

    # hurdle tiles, samples, presence per sample
    tiles = pd.read_csv(BX / "tiles.csv", index_col="tile_key").loc[tp.index]
    S = pd.read_pickle(HD / "sample_counts.pkl").astype(float)
    T = S.sum(1)
    kept = T.index[T >= G_RARE]
    Ps = (S.loc[kept, tp.columns].div(T[kept], axis=0) >= 1 / G_RARE)
    mem = tiles["sample_keys"].str.split(";").explode()
    mem = mem[mem.isin(kept) & mem.isin(samples)]
    si = pd.Series(np.arange(len(samples)), index=samples)
    cr = tiles["cruise"].to_numpy()
    plat = (tiles["platform_group"] == "NovaSeq 6000 group").to_numpy()
    logd = pd.read_csv(HD / "tile_depth.csv", index_col=0)["log10_read_pairs"].reindex(tp.index).to_numpy()
    X = np.hstack([np.ones((len(tp), 1)), plat[:, None].astype(float), SplineTransformer(n_knots=8, degree=3).fit_transform(logd[:, None])])
    # main-model tile of each hurdle tile (for the Granite-predicted composition)
    mt = mem.map(main_tile_of).dropna().groupby(level=0)
    nun, first = mt.nunique(), mt.first()
    say(f"hurdle tiles with samples in the composition set {len(nun):,}; mapping to one main-model tile {(nun == 1).sum():,}")
    hpos = np.full(len(tp), -1)
    for i, t in enumerate(tp.index):
        if t in nun.index and nun[t] == 1:
            hpos[i] = main_pos[first[t]]
    assert set(np.unique(cr)) <= set(b["cruises"]), "cruise names differ"
    kidx = {k: i for i, k in enumerate(kos)}
    hk = [kidx[k] for k in tp.columns]
    St, Dt = b["S"].sum(0), b["D"].sum(0)
    n_t, n_k = len(tp), len(hk)
    score_obs = np.full((n_t, n_k), np.nan)  # tile score over kept samples (presence)
    score_hat = np.full((n_t, n_k), np.nan)
    ab_obs = {}  # fold -> tile x over present samples (abundance)
    fold_of = {}
    tile_rows = {t: si[mem[mem.index == t].values].to_numpy() for t in tp.index if (mem.index == t).any()}
    pres_rows = {}
    for t, rows_ in tile_rows.items():
        pres_rows[t] = Ps.loc[np.array(samples)[rows_], tp.columns].to_numpy()
    # sample-level abundance on the target scale (log share - mean log share of the core KOs), for the ceiling
    sk = np.array(samples)
    Sh = S.reindex(sk)
    share = Sh.div(T.reindex(sk), axis=0)
    base = np.log(share[core].where(share[core] > 0)).mean(1).to_numpy()
    with np.errstate(divide="ignore"):
        Vs = np.log(share[list(tp.columns)].to_numpy()) - base[:, None]
    xab = {}
    for c in np.unique(cr):
        j = b["cruises"].index(c)
        F = (St - b["S"][j]) / np.maximum(Dt - b["D"][j], 1e-12)[None, :]
        Lo = np.log(pi_obs @ F.T + 1e-12)
        Lo = Lo[:, hk] - Lo[:, :nc].mean(1, keepdims=True)
        Lh = np.log(pi_hat @ F.T + 1e-12)
        Lh = Lh[:, hk] - Lh[:, :nc].mean(1, keepdims=True)
        A = np.full((n_t, n_k), np.nan, dtype=np.float32)
        for i, t in enumerate(tp.index):
            if t not in tile_rows:
                continue
            r_ = tile_rows[t]
            A[i] = np.nanmean(np.where(pres_rows[t], Lo[r_], np.nan), axis=0)
            if cr[i] == c:
                score_obs[i] = Lo[r_].mean(0)
                if hpos[i] >= 0:
                    score_hat[i] = Lh[hpos[i]]
        xab[c] = A
        fold_of[c] = (cr == c)
        say(f"  fold {c} done")
    # presence AUC within cruise
    yP = tp.to_numpy()
    res = pd.DataFrame(index=pd.Index(tp.columns, name="ko"))
    auc_o, auc_h = [], []
    for jk in range(n_k):
        y = yP[:, jk]
        ok = ~np.isnan(score_obs[:, jk])
        auc_o.append(within_auc(y[ok], score_obs[ok, jk], cr[ok]))
        ok2 = ~np.isnan(score_hat[:, jk])
        auc_h.append(within_auc(y[ok2], score_hat[ok2, jk], cr[ok2]))
    res["auc_within_oracle"], res["auc_within_route"] = auc_o, auc_h
    # abundance where present
    yA = ta.reindex(tp.index)[tp.columns].to_numpy()
    r2o, r2h, r2_rows = [], [], []
    ceil = []
    for jk, k in enumerate(tp.columns):
        m = (yP[:, jk] == 1) & ~np.isnan(yA[:, jk])
        if m.sum() < 30:
            r2o.append(np.nan), r2h.append(np.nan), ceil.append(np.nan)
            continue
        Xm = X[m]

        def adj(v):
            beta, *_ = np.linalg.lstsq(Xm, v, rcond=None)
            return v - (Xm @ beta - v.mean())

        ya = adj(yA[m, jk])
        crm = cr[m]
        po, ph = np.full(m.sum(), np.nan), np.full(m.sum(), np.nan)
        for c in np.unique(crm):
            xo = xab[c][m, jk]
            if np.isnan(xo).any():
                xo = np.where(np.isnan(xo), np.nanmean(xo), xo)
            xo = adj(xo)
            te, tr = crm == c, crm != c
            xm, ymn = xo[tr].mean(), ya[tr].mean()
            sl = ((xo[tr] - xm) * (ya[tr] - ymn)).sum() / max(((xo[tr] - xm) ** 2).sum(), 1e-12)
            po[te] = ymn + sl * (xo[te] - xm)
            xh = score_hat[m, jk]
            if not np.isnan(xh[te]).any():
                ph[te] = ymn + sl * (xh[te] - np.nanmean(xh[tr]))
        ss = ((ya - ya.mean()) ** 2).sum()
        r2o.append(1 - ((ya - po) ** 2).sum() / ss)
        ok = ~np.isnan(ph)
        r2h.append(1 - ((ya[ok] - ph[ok]) ** 2).sum() / ((ya[ok] - ya[ok].mean()) ** 2).sum() if ok.mean() > 0.9 else np.nan)
        # ceiling from replicate samples present in both
        sq, npair, kk = 0.0, 0, []
        for i in np.where(m)[0]:
            t = tp.index[i]
            pr = pres_rows[t][:, jk]
            kk.append(max(int(pr.sum()), 1))
            if pr.sum() >= 2:
                v = Vs[tile_rows[t][pr], jk]
                dd = v[:, None] - v[None, :]
                sq += (dd[np.triu_indices(len(v), 1)] ** 2).sum()
                npair += len(v) * (len(v) - 1) // 2
        if npair >= 10:
            ceil.append(1 - sq / npair / 2 * (1 / np.array(kk)).sum() / ss)
        else:
            ceil.append(np.nan)
    res["abund_r2_oracle"], res["abund_r2_route"], res["abund_ceiling"] = r2o, r2h, ceil
    h = pd.read_csv(HD / "hurdle_all.csv", index_col="ko")
    bb = pd.read_csv(HD / "base_all.csv", index_col="ko")
    res = res.join(h[["prevalence", "auc_within_tech", "auc_within_granite", "abund_r2", "name"]]).join(
        bb[["auc_within_base", "auc_within_c_tech", "euk_read_share", "domain"]])  # fmt: skip
    cov = b["A"].sum(0) / np.maximum(b["T2"].sum(0), 1)
    res["genus_coverage"] = pd.Series(cov, index=kos).reindex(res.index)
    res.round(4).to_csv(OUT / "hurdle_composition.csv")
    summary(res)


def summary(r):
    say("")
    say("presence, within-cruise AUC (median): oracle / route / Granite alone / base (Granite + tech) / tech; and abundance where "
        "present R2 (median): oracle / route / Granite (hurdle); ceiling; coverage")  # fmt: skip
    for k, g in [("all", r), *r.groupby("domain")]:
        say(f"  {k:12s} n {len(g):5,}: AUC {g['auc_within_oracle'].median():.3f} / {g['auc_within_route'].median():.3f} / "
            f"{g['auc_within_granite'].median():.3f} / {g['auc_within_base'].median():.3f} / {g['auc_within_tech'].median():.3f}; "
            f"abund R2 {g['abund_r2_oracle'].median():.3f} / {g['abund_r2_route'].median():.3f} / {g['abund_r2'].median():.3f}; "
            f"ceiling {g['abund_ceiling'].median():.3f}; coverage {g['genus_coverage'].median():.3f}")  # fmt: skip
    say(f"presence: Granite alone - oracle >= +0.05 for {(r['auc_within_granite'] - r['auc_within_oracle'] >= 0.05).sum():,}; "
        f"oracle - Granite >= +0.05 for {(r['auc_within_oracle'] - r['auc_within_granite'] >= 0.05).sum():,}")  # fmt: skip
    say(f"abundance: Granite - oracle >= +0.1 for {(r['abund_r2'] - r['abund_r2_oracle'] >= 0.1).sum():,}; "
        f"oracle - Granite >= +0.1 for {(r['abund_r2_oracle'] - r['abund_r2'] >= 0.1).sum():,}")  # fmt: skip
    (OUT / "hurdle_summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
