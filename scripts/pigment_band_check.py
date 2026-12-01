#!/usr/bin/env python3
"""R83: do blue/green reflectance bands drive the Synechococcus pigment genes that get past the community axes (R82)?

Tiles, targets, technical removal and folds as the main model (1,215 tiles, 13 cruises held out). Satellite
features per tile (test_ko_temperature.satellite_features): the 16 OLCI band means (Granite-normalised) and SST; band
ratios from reflectance (band * std + mean): log(Oa03/Oa06) 443/560, log(Oa04/Oa06) 490/560, log(Oa05/Oa06) 510/560,
and the OC4-style chlorophyll index log10(max(443, 490, 510) / 560).

1. Add one feature to the 5-axis community route (R82). Per fold: PCA of the training tiles' genus CLR (5 axes),
   Granite -> axes (ridge, cv); per KO OLS of the adjusted KO CLR on [observed axes, feature] on the training tiles,
   applied to [Granite-predicted axes, observed feature] of the held-out tile. Gain = held-out R2 minus the route
   alone. Compared for the 18 KOs where direct beats the route (R82), the phycobilisome KOs, and all KOs.
2. Phycoerythrin : phycocyanin gene ratio. Per sample log((cpeC + cpeD + cpeE + cpeS + 1) / (cpcA + cpcB + cpcC + cpcG
   + 1)) from the KO read counts (hurdle sample_counts.pkl; cpeB left out, Prochlorococcus carries it); tile mean over
   samples with >= 20 reads on each side; technical part removed in-sample. Within-cruise r with each band feature;
   held-out R2 (cruise held out) from: blue/green 490/560 alone (spline), chlorophyll index alone, SST alone, the
   5-axis route, Granite direct (32 PCs, ridge cv), route + 490/560.

Outputs: data/results/pigment_band_check/{feature_gain.csv, pe_pc_ratio.csv, pe_pc_tiles.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/pigment_band_check.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from biogoship import tiles as T  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "pigment_band_check"
CD = REPO / "data" / "results" / "ko_composition"
M = 5
PE = ["K05378", "K05379", "K05380", "K05382"]  # cpeC, cpeD, cpeE, cpeS
PC = ["K02284", "K02285", "K02286", "K02290"]  # cpcA, cpcB, cpcC, cpcG
PBS = {"K02286": "cpcC", "K02290": "cpcG", "K05377": "cpeB", "K05378": "cpeC", "K05379": "cpeD", "K05380": "cpeE",
       "K05382": "cpeS", "K05386": "cpeZ", "K02096": "apcE", "K05370": "pebB"}  # fmt: skip
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def r2(y, p):
    return 1 - ((y - p) ** 2).sum(0) / ((y - y.mean(0)) ** 2).sum(0)


def sat_table(d):
    s = pd.DataFrame(d["sat"], columns=[*T.OLCI_BANDS, "SST"])
    refl = s[T.OLCI_BANDS].to_numpy() * T.OLCI_STDS + T.OLCI_MEANS
    rr = np.clip(refl, 1e-5, None)
    f = s.copy()
    f["log_443_560"] = np.log(rr[:, 2] / rr[:, 5])
    f["log_490_560"] = np.log(rr[:, 3] / rr[:, 5])
    f["log_510_560"] = np.log(rr[:, 4] / rr[:, 5])
    f["chl_index"] = np.log10(rr[:, [2, 3, 4]].max(1) / rr[:, 5])
    return f.fillna(f.median())


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, ya, cr = list(d["kos"]), d["ya"], d["cr"]
    mm.TARGETS["genus_comp"] = CD / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    Gy = dg["ya"]
    F = sat_table(d)
    fcols = list(F.columns)
    Fv = F.to_numpy()
    Fz = (Fv - Fv.mean(0)) / Fv.std(0)
    route = np.full_like(ya, np.nan)
    gain_pred = {f: np.full_like(ya, np.nan) for f in fcols}
    Zhat_all = np.full((len(ya), M), np.nan)
    Zobs_all = np.full((len(ya), M), np.nan)
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        mu = Gy[tr].mean(0)
        _, _, Vt = np.linalg.svd(Gy[tr] - mu, full_matrices=False)
        Ztr, Zte = (Gy[tr] - mu) @ Vt[:M].T, (Gy[te] - mu) @ Vt[:M].T
        xtr, xte = mm.features_for("granite", d, np.where(tr)[0], np.where(te)[0], {})
        Zh, _ = mm.ridge(xtr, Ztr, xte, "cv", cr[tr])
        Zhat_all[te], Zobs_all[te] = Zh, Zte
        A = np.hstack([np.ones((tr.sum(), 1)), Ztr])
        beta, *_ = np.linalg.lstsq(A, ya[tr], rcond=None)
        route[te] = np.hstack([np.ones((te.sum(), 1)), Zh]) @ beta
        for j, f in enumerate(fcols):
            A2 = np.hstack([A, Fz[tr, j : j + 1]])
            b2, *_ = np.linalg.lstsq(A2, ya[tr], rcond=None)
            gain_pred[f][te] = np.hstack([np.ones((te.sum(), 1)), Zh, Fz[te, j : j + 1]]) @ b2
    r_route = r2(ya, route)
    z = np.load(mm.OUT / "predictions_clr_all_granite_cv.npz", allow_pickle=True)
    r_direct = r2(ya, z["predicted"].astype(float))
    gains = pd.DataFrame({f: r2(ya, p) - r_route for f, p in gain_pred.items()}, index=pd.Index(kos, name="ko"))
    gains.insert(0, "r2_route", r_route)
    gains.insert(0, "r2_direct", r_direct)
    gains.round(4).to_csv(OUT / "feature_gain.csv")
    ahead = gains.index[(r_direct - r_route) >= 0.1]
    pbs = [k for k in PBS if k in gains.index]
    say(f"5-axis route: median R2 {np.median(r_route):.3f}; direct {np.median(r_direct):.3f}; direct ahead >= 0.1: {len(ahead)}")
    tab = pd.DataFrame({"direct-ahead KOs (median gain)": gains.loc[ahead, fcols].median(),
                        "phycobilisome KOs (median gain)": gains.loc[pbs, fcols].median(),
                        "all KOs (median gain)": gains[fcols].median(),
                        "all KOs, 95th pct gain": gains[fcols].quantile(0.95)})  # fmt: skip
    say("\ngain in held-out R2 from adding one satellite feature to the 5-axis route:")
    say(tab.round(4).to_string())
    say("\nphycobilisome KOs: R2 direct / route / route + best feature (gain):")
    for k in pbs:
        g = gains.loc[k, fcols]
        say(f"  {PBS[k]:5s} {gains.loc[k, 'r2_direct']:.3f} / {gains.loc[k, 'r2_route']:.3f} / best {g.idxmax()} +{g.max():.3f}; "
            f"490/560 +{g['log_490_560']:.3f}, 443/560 +{g['log_443_560']:.3f}, chl index +{g['chl_index']:.3f}, SST +{g['SST']:.3f}")  # fmt: skip

    # 2. phycoerythrin : phycocyanin ratio
    S = pd.read_pickle(REPO / "data" / "results" / "hurdle" / "sample_counts.pkl").astype(float)
    pe, pc = S[[k for k in PE if k in S]].sum(1), S[[k for k in PC if k in S]].sum(1)
    ok = (pe >= 20) & (pc >= 20)
    ratio = np.log((pe + 1) / (pc + 1))[ok]
    rows = d["rows"]
    tile_of = rows.drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    rt = ratio[ratio.index.isin(tile_of.index)]
    yt = rt.groupby(tile_of.reindex(rt.index).to_numpy()).mean().reindex(d["unit"].index)
    m = yt.notna().to_numpy()
    say(f"\nPE:PC ratio: samples with >= 20 reads each side {int(ok.sum()):,}; tiles {m.sum():,} of {len(m):,}; "
        f"PE KOs {[k for k in PE if k in S]}, PC KOs {[k for k in PC if k in S]}")  # fmt: skip
    X = np.hstack([np.ones((m.sum(), 1)), d["plat"][m, None].astype(float),
                   SplineTransformer(n_knots=8, degree=3).fit_transform(d["logtot"][m, None])])  # fmt: skip
    y = yt.to_numpy()[m]
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    y = y - (X @ beta - y.mean())
    crm = cr[m]
    w = pd.DataFrame(Fv[m], columns=fcols).assign(y=y, cr=crm)
    wc = w.groupby("cr").transform(lambda v: v - v.mean())
    rw = wc.corr()["y"].drop("y")
    say("within-cruise r of the PE:PC ratio with each feature:")
    say(rw.round(3).sort_values().to_string())
    pooled_r = w.drop(columns="cr").corr()["y"].drop("y")
    preds = {k: np.full(m.sum(), np.nan) for k in ("490/560", "chl index", "SST", "route (5 axes)", "Granite direct", "route + 490/560")}
    idx = np.where(m)[0]
    for c in np.unique(crm):
        te, tr = crm == c, crm != c
        for lab, col in (("490/560", "log_490_560"), ("chl index", "chl_index"), ("SST", "SST")):
            j = fcols.index(col)
            sp = SplineTransformer(n_knots=6, degree=3, extrapolation="linear").fit(Fz[idx[tr], j : j + 1])
            A = np.hstack([np.ones((tr.sum(), 1)), sp.transform(Fz[idx[tr], j : j + 1])])
            bb, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
            preds[lab][te] = np.hstack([np.ones((te.sum(), 1)), sp.transform(Fz[idx[te], j : j + 1])]) @ bb
        A = np.hstack([np.ones((tr.sum(), 1)), Zobs_all[idx[tr]]])
        bb, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
        preds["route (5 axes)"][te] = np.hstack([np.ones((te.sum(), 1)), Zhat_all[idx[te]]]) @ bb
        j = fcols.index("log_490_560")
        A = np.hstack([A, Fz[idx[tr], j : j + 1]])
        bb, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
        preds["route + 490/560"][te] = np.hstack([np.ones((te.sum(), 1)), Zhat_all[idx[te]], Fz[idx[te], j : j + 1]]) @ bb
        xtr, xte = mm.features_for("granite", d, idx[tr], idx[te], {})
        p, _ = mm.ridge(xtr, y[tr][:, None], xte, "cv", crm[tr])
        preds["Granite direct"][te] = p[:, 0]
    say("\nPE:PC ratio, held-out R2 (13 cruises):")
    res = {k: float(r2(y[:, None], v[:, None])[0]) for k, v in preds.items()}
    for k, v in res.items():
        say(f"  {k:16s} {v:.3f}")
    pd.DataFrame({"within_cruise_r": rw, "pooled_r": pooled_r}).round(4).to_csv(OUT / "pe_pc_ratio.csv")
    pd.Series(res).round(4).to_csv(OUT / "pe_pc_ratio_heldout.csv", header=["r2"])
    pc_ = pd.DataFrame({"y": y, "f": w["log_490_560"], "cr": crm}).groupby("cr").apply(lambda g: g["y"].corr(g["f"]))
    say(f"per-cruise r(PE:PC, 490/560): {', '.join(f'{c} {v:+.2f}' for c, v in pc_.items())}; positive in {(pc_ > 0).sum()} of {len(pc_)}")
    pd.DataFrame({"tile_key": d["unit"].index[m], "cruise": crm, "lat": d["unit"]["sample_lat"].to_numpy()[m], "pe_pc": y,
                  "granite_direct": preds["Granite direct"]}).join(w[fcols].reset_index(drop=True)).round(5).to_csv(
        OUT / "pe_pc_tiles.csv", index=False)  # per tile, for the case-study figure (R89)
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
