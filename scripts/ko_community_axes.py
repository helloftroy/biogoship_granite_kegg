#!/usr/bin/env python3
"""R82: a low-dimensional community route. Is Granite's KO skill a community-composition model in disguise?

R80 found Granite direct (main model) ahead of the route through 649 separately predicted genera (median R2 0.105 vs
0.019), explained as error accumulation. Test: predict a few community axes from Granite and map them to the KOs.

Per fold (one cruise held out; everything below fitted on the training tiles only):
  community   genus CLR per tile (648 genera in >= 50% of libraries + other; tile mean of sample CLRs; technical part
              removed in-sample, as main_model.setup); R80's genus_clr_samples.csv
  axes        PCA of the training tiles' genus CLR; first m axes (m = 1, 2, 3, 5, 10, 20, 50)
  Granite     ridge from 32 Granite PCs to the m axis scores (cv penalty, leave-cruise-out inside the training cruises)
KO mappings:
  content     axes -> genus CLR (reconstruction mean + Z V') -> genus shares -> KO expectation through the gene
              content per genus of the training cruises (R80 f_kg) -> CLR over the 3,933 KOs; one linear calibration
              per KO on the training tiles (truncated observed axes), applied to the held-out tile
  linear      KO (adjusted CLR) regressed on the m observed axis scores (OLS) on the training tiles, applied to the
              held-out tile's axis scores
Each with the held-out tile's axes predicted by Granite (route) or observed (oracle, truncated to m axes).
Reference: content mapping with all genus columns (full rank, tile level), and Granite direct.
Scored as R80: held-out R2 of the main model's adjusted KO CLR, pooled over 13 folds; R2 / within-tile ceiling.

Inputs: data/results/ko_composition/{genus_clr_samples.csv, hurdle_build.pkl (gene content sums, R81)}
Outputs: data/results/ko_composition/community_axes.csv (per m: medians), community_axes_ko.csv (per KO for m in
SAVE_M), community_axes_summary.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/ko_community_axes.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "ko_composition"
MS = [1, 2, 3, 5, 10, 20, 50]
SAVE_M = [3, 5, 10, 20]
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def clr_k(L):
    return L - L.mean(axis=1, keepdims=True)


def r2cols(y, p):
    return 1 - ((y - p) ** 2).sum(0) / ((y - y.mean(0)) ** 2).sum(0)


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, ya, cr = d["kos"], d["ya"], d["cr"]
    nk = len(kos)
    mm.TARGETS["genus_comp"] = OUT / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    assert (dg["unit"].index == d["unit"].index).all()
    Gy = dg["ya"]  # tiles x genera, technical removed
    b = pd.read_pickle(OUT / "hurdle_build.pkl")
    assert b["kos"][:nk] == list(kos) and b["genera"] == list(dg["kos"])
    S, D = b["S"][:, :nk, :], b["D"]
    St, Dt = S.sum(0), D.sum(0)

    preds = {(mp, src, m): np.full_like(ya, np.nan) for mp in ("content", "linear") for src in ("route", "oracle") for m in MS}
    full = np.full_like(ya, np.nan)
    axis_r2 = {m: [] for m in MS}
    var_expl = []
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        j = b["cruises"].index(c)
        F = (St - S[j]) / np.maximum(Dt - D[j], 1e-12)[None, :]
        mu = Gy[tr].mean(0)
        U, sv, Vt = np.linalg.svd(Gy[tr] - mu, full_matrices=False)
        var_expl.append(np.cumsum(sv**2) / (sv**2).sum())
        Ztr_all, Zte_all = (Gy[tr] - mu) @ Vt.T, (Gy[te] - mu) @ Vt.T
        cache: dict = {}
        xtr, xte = mm.features_for("granite", d, np.where(tr)[0], np.where(te)[0], cache)
        Zhat_all, _ = mm.ridge(xtr, Ztr_all[:, : max(MS)], xte, "cv", cr[tr])

        def content_x(G):
            p = np.exp(G - G.max(1, keepdims=True))
            p /= p.sum(1, keepdims=True)
            return clr_k(np.log(p @ F.T + 1e-12))

        def calibrate(xtr_, xte_):
            xm, ym = xtr_.mean(0), ya[tr].mean(0)
            sl = ((xtr_ - xm) * (ya[tr] - ym)).sum(0) / np.maximum(((xtr_ - xm) ** 2).sum(0), 1e-12)
            return ym + sl * (xte_ - xm)

        # full rank reference (tile level, observed)
        full[te] = calibrate(content_x(Gy[tr]), content_x(Gy[te]))
        for m in MS:
            V = Vt[:m]
            Ztr, Zte, Zh = Ztr_all[:, :m], Zte_all[:, :m], Zhat_all[:, :m]
            axis_r2[m].append((Zte, Zh))
            xtr_ = content_x(mu + Ztr @ V)
            preds[("content", "oracle", m)][te] = calibrate(xtr_, content_x(mu + Zte @ V))
            preds[("content", "route", m)][te] = calibrate(xtr_, content_x(mu + Zh @ V))
            A = np.hstack([np.ones((tr.sum(), 1)), Ztr])
            beta, *_ = np.linalg.lstsq(A, ya[tr], rcond=None)
            preds[("linear", "oracle", m)][te] = np.hstack([np.ones((te.sum(), 1)), Zte]) @ beta
            preds[("linear", "route", m)][te] = np.hstack([np.ones((te.sum(), 1)), Zh]) @ beta
        say(f"  fold {c}: tiles {te.sum()}")
    z = np.load(mm.OUT / "predictions_clr_all_granite_cv.npz", allow_pickle=True)
    assert list(z["ko"]) == list(kos)
    direct = z["predicted"].astype(float)
    ce = pd.read_csv(mm.OUT / "ko_ceiling.csv", index_col="ko")["ceiling"].reindex(kos).clip(lower=0.1).to_numpy()
    r_direct = r2cols(ya, direct)
    r_full = r2cols(ya, full)
    ve = np.mean(var_expl, 0)
    say(f"\ngenus CLR: {Gy.shape[1]} columns, {len(Gy)} tiles; variance of the training tiles' genus CLR in the first axes "
        f"(mean over folds): " + ", ".join(f"{m}: {ve[m - 1]:.3f}" for m in MS))  # fmt: skip
    say(f"Granite direct: median R2 {np.median(r_direct):.3f}, pooled {mm.explained(ya, direct):.2%}; content route full rank, "
        f"observed: median {np.median(r_full):.3f}")  # fmt: skip
    rows, per_ko = [], pd.DataFrame(index=pd.Index(kos, name="ko"))
    per_ko["r2_direct"] = r_direct
    for m in MS:
        Zo = np.vstack([a for a, _ in axis_r2[m]])
        Zh = np.vstack([h for _, h in axis_r2[m]])
        ar2 = 1 - ((Zo - Zh) ** 2).sum(0) / ((Zo - Zo.mean(0)) ** 2).sum(0)
        row = {"m": m, "var_explained": ve[m - 1], "axis1_r2": ar2[0], "axes_r2_pooled": 1 - ((Zo - Zh) ** 2).sum() / ((Zo - Zo.mean(0)) ** 2).sum()}
        for mp in ("content", "linear"):
            for src in ("oracle", "route"):
                rr = r2cols(ya, preds[(mp, src, m)])
                row[f"{mp}_{src}_median"] = np.median(rr)
                row[f"{mp}_{src}_pooled"] = mm.explained(ya, preds[(mp, src, m)])
                row[f"{mp}_{src}_frac"] = np.median(rr / ce)
                if src == "route":
                    row[f"{mp}_route_minus_direct_median"] = np.median(rr - r_direct)
                    row[f"{mp}_route_r_with_direct"] = np.corrcoef(rr, r_direct)[0, 1]
                    row[f"{mp}_direct_ahead_0.1"] = int((r_direct - rr >= 0.1).sum())
                    row[f"{mp}_route_ahead_0.1"] = int((rr - r_direct >= 0.1).sum())
                if m in SAVE_M:
                    per_ko[f"r2_{mp}_{src}_m{m}"] = rr
        rows.append(row)
        say(f"m {m:2d} (genus var {ve[m - 1]:.3f}; axes Granite R2 pooled {row['axes_r2_pooled']:.3f}, axis 1 {ar2[0]:.3f}): "
            f"content oracle {row['content_oracle_median']:.3f} route {row['content_route_median']:.3f} | linear oracle "
            f"{row['linear_oracle_median']:.3f} route {row['linear_route_median']:.3f} | direct {np.median(r_direct):.3f}; "
            f"linear route - direct median {row['linear_route_minus_direct_median']:+.3f}, r {row['linear_route_r_with_direct']:.3f}")  # fmt: skip
    t = pd.DataFrame(rows)
    t.round(4).to_csv(OUT / "community_axes.csv", index=False)
    dom = pd.read_csv(REPO / "data/results/ko_domain/ko_domain_reads.csv", index_col="ko")["euk_read_share"].reindex(kos)
    per_ko["domain"] = np.select([dom > 0.9, dom <= 0.1], ["eukaryotic", "prokaryotic"], "mixed")
    per_ko["r2_full_oracle"] = r_full
    per_ko.round(4).to_csv(OUT / "community_axes_ko.csv")
    say("\nby read domain (median R2): direct; linear route m=3 / 5 / 10 / 20; content route m=5 / 20")
    for k, g in per_ko.groupby("domain"):
        say(f"  {k:12s} n {len(g):5,}: {g['r2_direct'].median():.3f}; " + " / ".join(f"{g[f'r2_linear_route_m{m}'].median():.3f}" for m in SAVE_M)
            + "; " + " / ".join(f"{g[f'r2_content_route_m{m}'].median():.3f}" for m in (5, 20)))  # fmt: skip
    (OUT / "community_axes_summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
