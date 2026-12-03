#!/usr/bin/env python3
"""Coverage project, part 2: where in the ocean's Granite embedding space is Bio-GO-SHIP thin? (next-paper groundwork)

Needs the ocean reference draw (CLUSTER.md X8: data/external/ocean_reference/...). See COVERAGE_PROJECT.md.

What is computed (one tile per reference point, is_best == 1):
 1. Projection. Bio-GO-SHIP scaler + PCA (64, random_state 0) -> 32 PCs, exactly as scripts/coverage_error.py (R106).
    Bio coordinates = the 8 state fractions predicted by the ridge fitted on all 1,215 Bio-GO-SHIP tiles.
 2. Drift checks. Raw band means / SST of reference vs Bio-GO-SHIP tiles; predicted fractions outside [-0.05, 1.05];
    reference tiles near land (within 50 km of a Natural Earth 110 m coast vertex) or near ice (OSTIA centre < -1.5 C).
 3. Cloud and daylight. Per point, from site_tile_status.csv: imageable = n_scenes > 0 (a daytime overpass exists),
    clear = a clear tile with an embedding. Cell = 10 deg latitude band x season (DJF/MAM/JJA/SON). Each point is one
    equal-area draw, so area share = share of points. Clear tile weight = 1 / P(clear | imageable, cell); a cell with
    fewer than 3 anchors among its imageable points uses the latitude band alone. Weights are normalised so the clear
    tiles carry the imageable area. Area never imageable (no daytime scene) and area imageable but in a cell with
    no clear tile are reported apart: that is the filter gap, separate from the cruise gap.
 4. Partition. Weighted k-means (k = 20, 30, 50; 10 starts, random_state 0) on the clear reference tiles, in raw32 and in
    bio space. Bio-GO-SHIP and external tiles go to the nearest centroid. Per cluster: cloud-corrected area share,
    Bio-GO-SHIP tile share, under-sampling ratio = area share / Bio-GO-SHIP share (inf when no Bio-GO-SHIP tile),
    median Bio-GO-SHIP leave-cruise-out state RMSE, external tiles per set.
 5. Reliability. d_bio of each reference tile = mean distance to its 5 nearest Bio-GO-SHIP tiles in bio space (all
    1,215). Expected state RMSE = the Bio-GO-SHIP leave-cruise-out curve: median RMSE in d_bio deciles, interpolated
    (held flat beyond the last decile, so far tiles are understated). Raw32 kNN distance is computed the same way.
 6. Raw vs bio disagreement: per reference tile, percentile of its raw32 distance minus percentile of its bio
    distance; Spearman rho of that difference with |lat|, SST, clear fraction, band brightness and band texture.
 7. Ranking: bio clusters (k = 30) by area share x median expected RMSE, for clusters with ratio > 2.

Outputs: data/results/coverage_reference/<set>/{reference_tiles.csv, clusters_<space>_k<k>.csv, cells.csv,
         summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_reference.py [--set ocean_reference] [--root DIR]
       (--root: alternative parent folder for <set>/, used to test the plumbing on a mock draw)
"""

import argparse
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.neighbors import BallTree, NearestNeighbors
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts"), str(REPO / "figures")]
import few_shot_external as fs  # noqa: E402
import main_model as mm  # noqa: E402
import sst_variant as sv  # noqa: E402
from coverage_error import knn_dist, state_coef  # noqa: E402
from make_cruise_line import land_rings  # noqa: E402
from offset_causes import NAMES  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
KS = (20, 30, 50)
K_MAIN = 30
SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def unzip_bundle(d: Path):
    if not (d / "tile_embeddings.npy").exists():
        with zipfile.ZipFile(d / "granite_embeddings_bundle.zip") as z:
            z.extractall(d)


def raw_features(paths, files):
    f = pd.concat([pd.read_csv(p) for p in files if p.exists()]).drop_duplicates("tile_path").set_index("tile_path")
    return f.reindex(paths)


def bgs_setup():
    """Bio-GO-SHIP model inputs, state model and leave-cruise-out state error (as coverage_error.py)."""
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    emb, cr, unit = d["emb"], d["cr"], d["unit"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    S = W8.loc[[f"BGS|{t}" for t in unit.index]].to_numpy()
    pen = mm.ridge(xb, S, xb[:2], "cv", cr)[1]
    lco_rmse, lco_dbio = np.zeros(len(xb)), np.zeros(len(xb))
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        p = fs.wridge(xb[tr], S[tr], xb[te], pen)
        lco_rmse[te] = np.sqrt(((S[te] - p) ** 2).mean(1))
        xm, _, B = state_coef(xb[tr], S[tr], pen)
        lco_dbio[te] = knn_dist((xb[tr] - xm) @ B, (xb[te] - xm) @ B)[0]
    xm, ym, B = state_coef(xb, S, pen)
    tp = unit["tile_path"].str.replace("/tiles_sst_l4/", "/tiles_sst_ostia/", regex=False) if sv.SST == "ostia" else unit["tile_path"]
    raw = raw_features(tp, [REPO / "data" / sv.EMB_DIR / "tile_raw_features.csv",
                            REPO / "data" / "faire" / sv.EMB_DIR / "tile_raw_features.csv"])  # fmt: skip
    return dict(ks=ks, kos=d["kos"], W8=W8, feat=feat, xb=xb, bio_off=(xm, B), bio=(xb - xm) @ B, pred=ym + (xb - xm) @ B,
                unit=unit, cr=cr, rmse=lco_rmse, dbio_lco=lco_dbio, raw=raw.reset_index(drop=True))  # fmt: skip


def load_reference(root: Path, st: str, feat, bio_off):
    """One row per reference point (all of them), with the clear tile's coordinates where one exists."""
    base = root / st
    ed = base / "embeddings_sst_l4"
    unzip_bundle(ed)
    pts = pd.read_csv(base / "points.csv")
    status = pd.read_csv(base / "manifests" / "site_tile_status.csv")
    status = status[status["position"] == "fixed"] if "position" in status else status
    pts = pts.merge(status.drop(columns=["section"], errors="ignore"), on="site_id", how="left")
    pts[["n_scenes", "n_valid"]] = pts[["n_scenes", "n_valid"]].fillna(0)
    e = pd.read_csv(ed / "sample_embeddings.csv")
    e = e[e["is_best"] == 1].drop_duplicates("sample_id").set_index("sample_id")
    pts = pts.join(e[["embedding_row", "tile_path", "tile_lat", "tile_lon", "tile_date", "valid_fraction", "sst_source"]], on="sample_id")
    pts["clear"] = pts["embedding_row"].notna()
    pts["imageable"] = (pts["n_scenes"] > 0) | pts["clear"]
    E = np.load(ed / "tile_embeddings.npy")
    c = pts["clear"].to_numpy()
    x = np.full((len(pts), 32), np.nan)
    x[c] = feat(E[pts.loc[c, "embedding_row"].astype(int).to_numpy()])
    xm, B = bio_off
    raw = raw_features(pts["tile_path"], [ed / "tile_raw_features.csv"]).reset_index(drop=True)
    log = base / "sst_l4_log.csv"
    if log.exists():
        lg = pd.read_csv(log)
        lg["key"] = lg["tile_path"].str.replace("/tiles/", "/tiles_sst_l4/", regex=False)
        pts["l4_centre_c"] = pts["tile_path"].map(lg.drop_duplicates("key").set_index("key")["l4_centre_k"]) - 273.15
    else:
        pts["l4_centre_c"] = np.nan
    return pts, x, raw


def coast_km(lat, lon):
    v = np.vstack([r for r in land_rings()])
    tree = BallTree(np.radians(v[:, ::-1]), metric="haversine")
    d, _ = tree.query(np.radians(np.c_[lat, lon]), k=1)
    return d[:, 0] * 6371.0


def cloud_weights(P):
    """P: all points. Returns per-point weight (0 for non-clear), and the cell table."""
    P = P.copy()
    P["band"] = (np.floor(P["lat"] / 10) * 10).astype(int)
    P["season"] = pd.to_datetime(P["day"]).dt.month.map(SEASON)
    P["cell"] = P["band"].astype(str) + "|" + P["season"]
    im = P[P["imageable"]]
    cell = im.groupby("cell").agg(n_img=("clear", "size"), n_clear=("clear", "sum"), n_anchor=("anchor", "nunique"))
    band = im.groupby("band").agg(n_img=("clear", "size"), n_clear=("clear", "sum"))
    use_cell = P["cell"].map(cell["n_anchor"]).fillna(0) >= 3
    p_cell = P["cell"].map(cell["n_clear"] / cell["n_img"])
    p_band = P["band"].map(band["n_clear"] / band["n_img"])
    P["p_clear"] = np.where(use_cell, p_cell, p_band)
    P["w"] = np.where(P["clear"], 1 / P["p_clear"], 0.0)
    # normalise: clear tiles carry exactly the imageable area that has any clear tile in its cell/band
    P["w"] *= P["imageable"].sum() / P["w"].sum() if P["w"].sum() else 0
    tab = P.groupby(["band", "season"]).agg(n=("clear", "size"), n_imageable=("imageable", "sum"), n_clear=("clear", "sum"),
                                            n_anchor=("anchor", "nunique"), p_clear=("p_clear", "first")).reset_index()  # fmt: skip
    return P, tab


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="ocean_reference")
    ap.add_argument("--root", type=Path, default=EXT)
    a = ap.parse_args()
    out = REPO / "data" / "results" / "coverage_reference" / (a.set + sv.SUFFIX)
    out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)

    B = bgs_setup()
    P, x, rawr = load_reference(a.root, a.set, B["feat"], B["bio_off"])
    c = P["clear"].to_numpy()
    xm, Bc = B["bio_off"]
    ym = B["pred"].mean(0)
    bio = np.full((len(P), 8), np.nan)
    bio[c] = (x[c] - xm) @ Bc
    pred = bio + ym
    say(f"Reference set {a.set}: {len(P)} points ({P['anchor'].nunique()} anchors); imageable (>= 1 daytime scene) "
        f"{P['imageable'].sum()} ({P['imageable'].mean():.3f}); clear tile with embedding {c.sum()} ({c.mean():.3f}); "
        f"clear share of imageable {c.sum() / max(P['imageable'].sum(), 1):.3f}")

    # 2. drift
    say("\n2. Drift checks: reference clear tiles vs the 1,215 Bio-GO-SHIP tiles (raw band statistics; 5th / 50th / 95th pct)")
    cols = [k for k in B["raw"].columns if k.endswith("_mean") or k.endswith("_std")]
    t = []
    for k in cols:
        rb, rr = B["raw"][k].dropna(), rawr.loc[c, k].dropna()
        if len(rr):
            t.append({"feature": k, **{f"bgs_p{q}": np.percentile(rb, q) for q in (5, 50, 95)},
                      **{f"ref_p{q}": np.percentile(rr, q) for q in (5, 50, 95)},
                      "ref_outside_bgs_p1_p99": np.mean((rr < np.percentile(rb, 1)) | (rr > np.percentile(rb, 99)))})  # fmt: skip
    say(pd.DataFrame(t).round(3).to_string(index=False))
    P["coast_km"] = coast_km(P["lat"].to_numpy(), P["lon"].to_numpy())
    P["near_land"] = P["coast_km"] < 50
    P["near_ice"] = P["l4_centre_c"] < -1.5
    bad = c & ((pred < -0.05) | (pred > 1.05)).any(1)
    P["pred_out_of_range"] = bad
    say(f"Clear reference tiles near land (< 50 km from a 110 m coast vertex) {int((P['near_land'] & c).sum())}; near ice "
        f"(OSTIA < -1.5 C) {int((P['near_ice'] & c).sum())}; any predicted fraction outside [-0.05, 1.05] {int(bad.sum())} "
        f"({bad.sum() / max(c.sum(), 1):.3f}); Bio-GO-SHIP in-sample for comparison "
        f"{int(((B['pred'] < -0.05) | (B['pred'] > 1.05)).any(1).sum())} of {len(B['pred'])}")
    say("Predicted state fraction, reference clear tiles (min / 1st pct / median / 99th pct / max) vs Bio-GO-SHIP observed range:")
    S_obs = B["W8"].loc[[f"BGS|{t}" for t in B["unit"].index]]
    for j, s in enumerate(S_obs.columns):
        v = pred[c, j]
        say(f"  {s} {NAMES[s]}: {v.min():.3f} / {np.percentile(v, 1):.3f} / "
            f"{np.median(v):.3f} / {np.percentile(v, 99):.3f} / {v.max():.3f}; Bio-GO-SHIP observed "
            f"{S_obs[s].min():.3f}-{S_obs[s].max():.3f}")

    # 3. cloud and daylight
    P, cells = cloud_weights(P)
    cells.to_csv(out / "cells.csv", index=False)
    no_img = ~P["imageable"]
    gap = P["imageable"] & (P["w"] == 0) & ~P["clear"] & P["p_clear"].fillna(0).eq(0)
    say("\n3. Cloud and daylight (each point = equal ocean area)")
    say(f"  never imageable (no daytime scene within the window): {no_img.mean():.3f} of ocean area")
    say(f"  imageable, but no clear tile anywhere in its cell or band: {gap.mean():.3f}")
    say(f"  imageable and cloudy (covered by weighting): {(P['imageable'] & ~P['clear'] & ~gap).mean():.3f}; clear: {P['clear'].mean():.3f}")
    say("  by 10 deg latitude band: share imageable, P(clear | imageable)")
    bt = P.groupby("band").agg(n=("clear", "size"), imageable=("imageable", "mean"), clear=("clear", "mean"))
    bt["p_clear_given_img"] = P[P["imageable"]].groupby("band")["clear"].mean()
    say(bt.round(3).to_string())
    say(f"  weight range (clear tiles): {P.loc[c, 'w'].min():.2f}-{P.loc[c, 'w'].max():.2f}; effective n "
        f"{P['w'].sum() ** 2 / (P['w'] ** 2).sum():.0f} of {c.sum()}")

    # 5. reliability (needed for cluster tables)
    d_bio, _ = knn_dist(B["bio"], bio[c])
    d_raw, _ = knn_dist(B["xb"], x[c])
    q = np.percentile(B["dbio_lco"], np.arange(0, 101, 10))
    mids = [np.median(B["dbio_lco"][(B["dbio_lco"] >= lo) & (B["dbio_lco"] <= hi)]) for lo, hi in zip(q[:-1], q[1:])]
    meds = [np.median(B["rmse"][(B["dbio_lco"] >= lo) & (B["dbio_lco"] <= hi)]) for lo, hi in zip(q[:-1], q[1:])]
    P["d_bio"], P["d_raw32"], P["exp_rmse"] = np.nan, np.nan, np.nan
    P.loc[c, "d_bio"], P.loc[c, "d_raw32"] = d_bio, d_raw
    P.loc[c, "exp_rmse"] = np.interp(d_bio, mids, meds)
    say("\n5. Reliability: bio distance of reference tiles to all Bio-GO-SHIP tiles vs Bio-GO-SHIP leave-cruise-out distances")
    say("  Bio-GO-SHIP LCO curve (d_bio decile median -> median state RMSE): "
        + ", ".join(f"{m:.3f}->{r:.3f}" for m, r in zip(mids, meds)))
    w = P.loc[c, "w"].to_numpy()

    def wq(v, p):
        o = np.argsort(v)
        cw = np.cumsum(w[o]) / w.sum()
        return v[o][np.searchsorted(cw, p)]

    say(f"  reference d_bio, area-weighted quartiles: {wq(d_bio, .25):.3f} / {wq(d_bio, .5):.3f} / {wq(d_bio, .75):.3f}; "
        f"Bio-GO-SHIP LCO quartiles {np.percentile(B['dbio_lco'], 25):.3f} / {np.median(B['dbio_lco']):.3f} / "
        f"{np.percentile(B['dbio_lco'], 75):.3f}")
    say(f"  area share beyond the Bio-GO-SHIP LCO 90th percentile ({np.percentile(B['dbio_lco'], 90):.3f}): "
        f"{w[d_bio > np.percentile(B['dbio_lco'], 90)].sum() / w.sum():.3f}")
    say(f"  area-weighted median expected state RMSE {wq(P.loc[c, 'exp_rmse'].to_numpy(), .5):.3f} "
        f"(Bio-GO-SHIP LCO observed median {np.median(B['rmse']):.3f})")

    # 4. partition
    ext = []
    for st, lab in fs.SETS.items():
        D = fs.load_set(st, lab, B["kos"], B["feat"], B["W8"])
        nm = [lab if st != "jgi_flinkstrom" else ("Monterey Bay" if s == "JGI_MontereyBay" else "JGI other sites") for s in D["meta"]["section"]]
        ext.append(pd.DataFrame({"set": nm, "row": range(len(nm))}).assign(_x=list(D["x"])))
    ext = pd.concat(ext, ignore_index=True).drop_duplicates(subset=["set", "row"])
    xe = np.vstack(ext["_x"].to_numpy())
    space = {"raw32": (x[c], B["xb"], xe), "bio": (bio[c], B["bio"], (xe - xm) @ Bc)}
    say("\n4. Partition (weighted k-means on clear reference tiles; area = cloud-corrected weight)")
    tabs = {}
    for sp, (r, b, e) in space.items():
        r, b, e = (np.asarray(v, dtype=np.float64) for v in (r, b, e))
        for k in KS:
            km = KMeans(n_clusters=k, n_init=10, random_state=0).fit(r, sample_weight=w)
            lr, lb, le = km.labels_, km.predict(b), km.predict(e)
            if k == K_MAIN:
                P.loc[c, f"cl_{sp}"] = lr
            T = pd.DataFrame({"area_share": pd.Series(w).groupby(lr).sum() / w.sum(), "n_ref": pd.Series(lr).value_counts()})
            T["n_bgs"] = pd.Series(lb).value_counts()
            T = T.reindex(range(k)).fillna({"n_bgs": 0, "n_ref": 0, "area_share": 0})
            T["bgs_share"] = T["n_bgs"] / len(lb)
            T["ratio"] = T["area_share"] / T["bgs_share"].replace(0, np.nan)
            T.loc[T["n_bgs"] == 0, "ratio"] = np.inf
            T["n_bgs_cruises"] = pd.Series(B["cr"]).groupby(lb).nunique()
            T["bgs_lco_rmse_med"] = pd.Series(B["rmse"]).groupby(lb).median()
            ci = np.flatnonzero(c)
            T["exp_rmse_med"] = P.loc[ci, "exp_rmse"].groupby(lr).median().reindex(range(k)).to_numpy()
            T["lat_med"] = P.loc[ci, "lat"].groupby(lr).median().reindex(range(k)).to_numpy()
            T["abs_lat_med"] = P.loc[ci, "lat"].abs().groupby(lr).median().reindex(range(k)).to_numpy()
            T["lon_med"] = P.loc[ci, "lon"].groupby(lr).median().reindex(range(k)).to_numpy()
            T["top_season"] = P.loc[ci, "season"].groupby(lr).agg(lambda s: s.value_counts().index[0]).reindex(range(k)).to_numpy()
            T["n_anchors"] = P.loc[ci, "anchor"].groupby(lr).nunique().reindex(range(k)).to_numpy()
            # dominant predicted state of the cluster (area-weighted mean of predicted fractions)
            pw = pd.DataFrame(pred[c] * w[:, None]).groupby(lr).sum().div(pd.Series(w).groupby(lr).sum(), axis=0)
            T["dominant_state"] = [S_obs.columns[i] for i in pw.reindex(range(k)).fillna(-1).to_numpy().argmax(1)]
            for s in ext["set"].unique():
                T[f"n_{s}"] = pd.Series(le[ext["set"].to_numpy() == s]).value_counts().reindex(range(k)).fillna(0).astype(int)
            T.index.name = "cluster"
            T.round(4).to_csv(out / f"clusters_{sp}_k{k}.csv")
            tabs[(sp, k)] = T
            und = T[T["ratio"] > 2]
            say(f"  {sp}, k = {k}: clusters with no Bio-GO-SHIP tile {int((T['n_bgs'] == 0).sum())} "
                f"(area {T.loc[T['n_bgs'] == 0, 'area_share'].sum():.3f}); ratio > 2: {len(und)} (area {und['area_share'].sum():.3f}); "
                f"Spearman rho(ratio, Bio-GO-SHIP LCO RMSE) over clusters with >= 10 Bio-GO-SHIP tiles: "
                f"{spearmanr(T.loc[T['n_bgs'] >= 10, 'ratio'], T.loc[T['n_bgs'] >= 10, 'bgs_lco_rmse_med'])[0]:.3f}")
    for sp in space:
        say(f"\n  {sp}, k = {K_MAIN}, sorted by under-sampling ratio:")
        say(tabs[(sp, K_MAIN)].sort_values("ratio", ascending=False).round(3).to_string())
    a_r, a_b = P.loc[c, "cl_raw32"].astype(int), P.loc[c, "cl_bio"].astype(int)
    ur = tabs[("raw32", K_MAIN)]["ratio"].gt(2).reindex(a_r).to_numpy()
    ub = tabs[("bio", K_MAIN)]["ratio"].gt(2).reindex(a_b).to_numpy()
    say(f"\n6. Raw vs bio (k = {K_MAIN}): area share in an under-sampled cluster (ratio > 2): raw only "
        f"{w[ur & ~ub].sum() / w.sum():.3f}, bio only {w[~ur & ub].sum() / w.sum():.3f}, both {w[ur & ub].sum() / w.sum():.3f}, "
        f"neither {w[~ur & ~ub].sum() / w.sum():.3f}")
    pr = pd.Series(d_raw).rank(pct=True).to_numpy() - pd.Series(d_bio).rank(pct=True).to_numpy()
    P.loc[c, "rawpct_minus_biopct"] = pr
    oa = [k for k in rawr.columns if k.startswith("Oa") and k.endswith("_mean")]
    os_ = [k for k in rawr.columns if k.startswith("Oa") and k.endswith("_std")]
    drv = {"abs_lat": P.loc[c, "lat"].abs().to_numpy(), "ostia_sst_c": P.loc[c, "l4_centre_c"].to_numpy(),
           "valid_fraction": P.loc[c, "valid_fraction"].to_numpy(), "band_mean_avg": rawr.loc[c, oa].mean(1).to_numpy(),
           "band_std_avg": rawr.loc[c, os_].mean(1).to_numpy(), "coast_km": P.loc[c, "coast_km"].to_numpy()}  # fmt: skip
    say("  Spearman rho of (raw32 distance percentile - bio distance percentile) with: "
        + ", ".join(f"{k} {spearmanr(pr, v, nan_policy='omit')[0]:.3f}" for k, v in drv.items()))

    # 7. ranking
    T = tabs[("bio", K_MAIN)].copy()
    T["priority"] = T["area_share"] * T["exp_rmse_med"]
    R = T[T["ratio"] > 2].sort_values("priority", ascending=False)
    say(f"\n7. Under-sampled bio clusters (k = {K_MAIN}, ratio > 2) by area share x median expected RMSE:")
    say(R[["area_share", "n_bgs", "ratio", "exp_rmse_med", "priority", "lat_med", "lon_med", "top_season", "n_anchors",
           "dominant_state", *[k for k in R.columns if k.startswith("n_") and k not in ("n_ref", "n_bgs", "n_bgs_cruises", "n_anchors")]]]
        .round(4).to_string())  # fmt: skip

    keep = ["anchor", "point", "sample_id", "lat", "lon", "day", "band", "season", "n_scenes", "n_valid", "imageable", "clear",
            "p_clear", "w", "coast_km", "near_land", "near_ice", "l4_centre_c", "pred_out_of_range", "d_bio", "d_raw32",
            "exp_rmse", "cl_raw32", "cl_bio", "rawpct_minus_biopct"]  # fmt: skip
    T = P[keep].copy()
    for j, s in enumerate(S_obs.columns):
        T[f"pred_{s}"] = pred[:, j]
    T.round(5).to_csv(out / "reference_tiles.csv", index=False)
    (out / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
