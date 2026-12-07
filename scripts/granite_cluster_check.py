#!/usr/bin/env python3
"""Coverage project: quick check, before the seasonal draw (X10) returns. Is Granite's own space clustered, do the
sampled sets (Bio-GO-SHIP, external) sit in particular clusters, and do clusters mark where predictions fail? (R113)

Unsupervised Granite space, no state model: StandardScaler + PCA fitted on the clear X8 ocean reference tiles (the
ocean as imaged; all-OSTIA SST), N_PC components. Bio-GO-SHIP (1,215) and external tiles are projected into it.
Run with BGS_SST=ostia so every set has the same SST source.

 1. Clusterability. k-means (k = 2..40, 10 starts) on the reference tiles: silhouette and within-cluster variance,
    against a null of the same size drawn from a Gaussian with the reference covariance (no clusters by construction;
    5 draws). Gap = log(W_null) - log(W_real). Hopkins statistic (0.5 = random, -> 1 = clustered).
 2. Grouping of the sampled sets. Every tile goes to the nearest reference centroid (k = K_MAIN). Per set: number of
    clusters hit, effective number of clusters (exp of the entropy), against random draws of the same size from the
    reference (cloud-weighted, so draws follow ocean area). Per cluster: area share (cloud-corrected), Bio-GO-SHIP
    share, under-sampling ratio.
 3. Do clusters mark error? Bio-GO-SHIP leave-cruise-out state error (sum of squares over the 8 states, as
    coverage_error.py) and external zero-shot error (Bio-GO-SHIP model alone). Share of error variance between
    clusters (eta^2, log error) against 1,000 label permutations within set; Spearman of per-cluster median error with
    the under-sampling ratio; and, for comparison, Spearman of error with the distance to the 5 nearest Bio-GO-SHIP
    tiles in this Granite space (leave-cruise-out for Bio-GO-SHIP).

--ref x10 (R115): the reference is the seasonal draw (CLUSTER.md X10; round-1 tiles so far) instead of X8. One tile per
point and season (tiles shared by two points counted once; tiles without SST dropped). Area weights: the coastal
stratum carries the 5-100 km band (|lat| <= 70), whose area share f = share of the open-stratum points (uniform by
area) that fall in it; open tiles outside the band carry 1 - f; open tiles inside the band join the band. Within each,
the four seasons weigh the same and tiles within a season equally (no cloud correction: each try is the clearest
overpass). The k scan is unweighted (structure of the imaged tiles); partitions are area-weighted, as for X8. Extra:
 4. Clusters by stratum and season; seasonal switching: for points clear in two seasons, share of season pairs in the
    same cluster, vs pairs of points of the same anchor and season (spatial neighbours <= 250 km apart).

Outputs: data/results/coverage_reference/granite_clusters[_x10]<SUFFIX>/{summary.txt, tiles.csv, clusters_k<K>.csv, k_scan.csv}
Usage: BGS_SST=ostia OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/granite_cluster_check.py [--ref x8|x10]
"""

import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts"), str(REPO / "figures")]
import few_shot_external as fs  # noqa: E402
import main_model as mm  # noqa: E402
import sst_variant as sv  # noqa: E402
from coverage_error import state_coef  # noqa: E402
from coverage_reference import unzip_bundle  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
N_PC = 32
KS = list(range(2, 21)) + [25, 30, 35, 40]
SEASONS = ["DJF", "MAM", "JJA", "SON"]
K_MAIN = (12, 30)
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def hopkins(X, rng, m=200):
    nn = NearestNeighbors(n_neighbors=2).fit(X)
    idx = rng.choice(len(X), m, replace=False)
    w = nn.kneighbors(X[idx])[0][:, 1]
    U = rng.uniform(X.min(0), X.max(0), (m, X.shape[1]))
    u = nn.kneighbors(U, n_neighbors=1)[0][:, 0]
    return u.sum() / (u.sum() + w.sum())


def eta2(y, g):
    y = np.asarray(y, float)
    m = pd.Series(y).groupby(np.asarray(g)).transform("mean").to_numpy()
    return ((m - y.mean()) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def load_x8():
    ref_dir = EXT / "ocean_reference" / "embeddings_sst_l4"  # X8: all-OSTIA SST already
    unzip_bundle(ref_dir)
    R = pd.read_csv(REPO / "data" / "results" / "coverage_reference" / "ocean_reference_ostia" / "reference_tiles.csv")
    R = R[R["clear"]].copy()
    se = pd.read_csv(ref_dir / "sample_embeddings.csv")
    se = se[se["is_best"] == 1].drop_duplicates("sample_id").set_index("sample_id")
    R["embedding_row"] = R["sample_id"].map(se["embedding_row"]).astype(int)
    R["stratum"], R["point_id"] = "open", R["sample_id"]
    return R, np.load(ref_dir / "tile_embeddings.npy")[R["embedding_row"].to_numpy()], R["w"].to_numpy()


def load_x10():
    base = EXT / "seasonal_reference"
    ref_dir = base / "embeddings_sst_l4"
    unzip_bundle(ref_dir)
    P = pd.read_csv(base / "points.csv").set_index("point_id")
    se = pd.read_csv(ref_dir / "sample_embeddings.csv")
    se = se[se["is_best"] == 1]
    # R117/R118: the rounds 2-3 final SST fill reused stale OSTIA files, so its manifest marks 2,756 round-1 tiles "none"
    # although their tiles (and embeddings, byte-identical to round1_backup) have SST. SST validity of a round-1 tile is
    # therefore taken from the round-1 manifest too; new tiles without SST (embedded with an empty channel) stay out until
    # cluster/seasonal_sst_refill.sbatch and a new embedding.
    r1 = base / "round1_backup" / "sample_embeddings.csv"
    ok = se["sst_valid_fraction"] > 0
    if r1.exists():
        s1 = pd.read_csv(r1, usecols=["sample_id", "is_best", "sst_valid_fraction"])
        ok |= se["sample_id"].isin(s1.loc[(s1["is_best"] == 1) & (s1["sst_valid_fraction"] > 0), "sample_id"])
    say(f"X10 tiles with SST: {ok.sum():,} of {len(se):,} (no SST, left out: {(~ok).sum():,})")
    se = se[ok].drop_duplicates("sample_id")
    se = se.drop_duplicates("embedding_row")  # two nearby points moved to the same clear window: one tile
    se["point_id"] = se["sample_id"].str.rsplit("_", n=1).str[0]
    se["season"] = se["sample_id"].str.rsplit("_", n=1).str[1].str[:3]
    se["try"] = se["sample_id"].str[-1].astype(int)
    R = se[["sample_id", "point_id", "season", "try", "tile_date", "tile_lat", "tile_lon", "embedding_row"]].join(P[["anchor", "stratum", "lat", "lon", "coast_km"]], on="point_id")
    op = P[P["stratum"] == "open"]
    band = lambda d: (d["coast_km"] >= 5) & (d["coast_km"] <= 100) & (d["lat"].abs() <= 70)  # noqa: E731
    f = band(op).mean()
    R["group"] = np.where((R["stratum"] == "coastal") | band(R), "band", "offshore")
    n = R.groupby(["group", "season"])["sample_id"].transform("size")
    R["w"] = np.where(R["group"] == "band", f, 1 - f) / 4 / n
    say(f"X10 reference: {len(R)} tiles (coastal {(R['stratum'] == 'coastal').sum()}, open {(R['stratum'] == 'open').sum()}); "
        f"coastal band area share f = {f:.3f} (open-stratum points in the band, of {len(op)}); tiles per group and season:")
    say(R.groupby(["group", "season"]).size().unstack()[SEASONS].to_string())
    return R.reset_index(drop=True), np.load(ref_dir / "tile_embeddings.npy")[R["embedding_row"].to_numpy()], R["w"].to_numpy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", choices=["x8", "x10"], default="x8")
    a = ap.parse_args()
    OUT = REPO / "data" / "results" / "coverage_reference" / ("granite_clusters" + ("_x10" if a.ref == "x10" else "") + sv.SUFFIX)
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    pd.set_option("display.width", 250)

    # --- data
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, emb, cr, unit = d["kos"], d["emb"], d["cr"], d["unit"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    S = W8.loc[[f"BGS|{t}" for t in unit.index]].to_numpy()
    # Bio-GO-SHIP state model as in coverage_error.py (its own scaler + PCA), for the error labels only
    sc0 = StandardScaler().fit(emb)
    p0 = PCA(n_components=64, random_state=0).fit(sc0.transform(emb))
    feat0 = lambda e: p0.transform(sc0.transform(e))[:, :32]  # noqa: E731
    xb0 = feat0(emb)
    pen = mm.ridge(xb0, S, xb0[:2], "cv", cr)[1]
    err_b = np.zeros(len(xb0))
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        err_b[te] = ((S[te] - fs.wridge(xb0[tr], S[tr], xb0[te], pen)) ** 2).sum(1)
    ext = []
    for st, lab in fs.SETS.items():
        D = fs.load_set(st, lab, kos, feat0, W8)
        E = sv.ext_embeddings(EXT, st)[D["meta"]["date"].astype(int).to_numpy()]
        e = ((D["states"] - fs.wridge(xb0, S, D["x"], pen)) ** 2).sum(1)
        nm = [lab if st != "jgi_flinkstrom" else ("Monterey Bay" if s == "JGI_MontereyBay" else "JGI other sites") for s in D["meta"]["section"]]
        ext.append(pd.DataFrame({"set": nm, "group": D["meta"]["section"], "err": e, "_E": list(E)}))
    ext = pd.concat(ext, ignore_index=True)

    R, ER, w = load_x10() if a.ref == "x10" else load_x8()
    w = w / w.sum()

    # --- Granite space, fitted on the ocean
    sc = StandardScaler().fit(ER)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(ER))
    g = lambda e: pca.transform(sc.transform(e))[:, :N_PC]  # noqa: E731
    xr, xb, xe = g(ER), g(emb), g(np.vstack(ext["_E"].to_numpy()))
    ev = pca.explained_variance_ratio_
    say(f"Granite space: StandardScaler + PCA on {len(xr)} clear {a.ref.upper()} reference tiles (SST variant {sv.SST}); "
        f"variance explained by PC1-5 {np.round(ev[:5], 3).tolist()}, by {N_PC} PCs {ev[:N_PC].sum():.3f}")
    say(f"Projected: Bio-GO-SHIP {len(xb)} tiles, external {len(xe)} ({ext['set'].value_counts().to_dict()})")

    # --- 1. clusterability
    cov = np.cov(xr, rowvar=False)
    nulls = [rng.multivariate_normal(xr.mean(0), cov, len(xr)) for _ in range(5)]
    rows = []
    for k in KS:
        km = KMeans(k, n_init=10, random_state=0).fit(xr)
        sil = silhouette_score(xr, km.labels_, sample_size=min(len(xr), 5000), random_state=0)
        wn, sn = [], []
        for Z in nulls:
            kz = KMeans(k, n_init=10, random_state=0).fit(Z)
            wn.append(np.log(kz.inertia_))
            sn.append(silhouette_score(Z, kz.labels_, sample_size=min(len(Z), 5000), random_state=0))
        rows.append({"k": k, "silhouette": sil, "silhouette_null": np.mean(sn), "silhouette_null_sd": np.std(sn),
                     "gap": np.mean(wn) - np.log(km.inertia_), "gap_sd": np.std(wn)})  # fmt: skip
    K = pd.DataFrame(rows)
    K.round(4).to_csv(OUT / "k_scan.csv", index=False)
    say("\n1. Clusterability: k-means on the reference tiles vs a Gaussian null with the same covariance (5 draws)")
    say(K.round(3).to_string(index=False))
    hr = [hopkins(xr[:, :5], rng) for _ in range(5)]
    hn = [hopkins(nulls[0][:, :5], rng) for _ in range(5)]
    say(f"Hopkins (PC1-5; 0.5 = uniform): reference {np.mean(hr):.3f}, Gaussian null {np.mean(hn):.3f}")

    # --- 2 and 3 per k
    T = pd.concat([
        pd.DataFrame({"set": "reference", "group": R["anchor"].astype(str).to_numpy(), "lat": R["lat"], "lon": R["lon"], "w": w, "err": np.nan,
                      "stratum": R["stratum"].to_numpy(), "season": R.get("season", pd.Series("", index=R.index)).to_numpy(),
                      "point_id": R["point_id"].to_numpy()}),
        pd.DataFrame({"set": "Bio-GO-SHIP", "group": cr, "lat": unit["sample_lat"].to_numpy(), "lon": unit["sample_lon"].to_numpy(), "w": np.nan, "err": err_b}),
        ext[["set", "group", "err"]].assign(lat=np.nan, lon=np.nan, w=np.nan),
    ], ignore_index=True)  # fmt: skip
    X = np.vstack([xr, xb, xe])
    for i in range(1, 4):
        T[f"pc{i}"] = X[:, i - 1]
    # distance to the 5 nearest Bio-GO-SHIP tiles in Granite space (leave-cruise-out for Bio-GO-SHIP)
    dg = np.full(len(T), np.nan)
    ib = np.flatnonzero(T["set"] == "Bio-GO-SHIP")
    for c in np.unique(cr):
        te = cr == c
        dg[ib[te]] = NearestNeighbors(n_neighbors=5).fit(xb[~te]).kneighbors(xb[te])[0].mean(1)
    nb = NearestNeighbors(n_neighbors=5).fit(xb)
    o = T["set"] != "Bio-GO-SHIP"
    dg[o.to_numpy()] = nb.kneighbors(X[o.to_numpy()])[0].mean(1)
    T["d_granite"] = dg
    sets = ["Bio-GO-SHIP"] + [s for s in ext["set"].unique()]
    T["log_err"] = np.log10(T["err"])

    for k in K_MAIN:
        km = KMeans(k, n_init=10, random_state=0).fit(xr, sample_weight=w)
        T[f"cl_k{k}"] = km.predict(X)
        lab = T[f"cl_k{k}"].to_numpy()
        say(f"\n2. Grouping, k = {k} (reference clusters, weighted by cloud-corrected area)")
        area = pd.Series(w).groupby(lab[: len(xr)]).sum().reindex(range(k), fill_value=0)
        C = pd.DataFrame({"area_share": area})
        for s in sets:
            m = (T["set"] == s).to_numpy()
            C[f"n_{s}"] = pd.Series(lab[m]).value_counts().reindex(range(k), fill_value=0)
        C["bgs_share"] = C["n_Bio-GO-SHIP"] / C["n_Bio-GO-SHIP"].sum()
        C["ratio"] = C["area_share"] / C["bgs_share"]
        for s in sets:
            m = (T["set"] == s).to_numpy()
            C[f"med_err_{s}"] = T[m].groupby(f"cl_k{k}")["err"].median().reindex(range(k))
        C["med_d_granite_ref"] = T[T["set"] == "reference"].groupby(f"cl_k{k}")["d_granite"].median().reindex(range(k))
        C.round(4).to_csv(OUT / f"clusters_k{k}.csv", index_label="cluster")
        cols = ["area_share", "bgs_share", "ratio"] + [f"n_{s}" for s in sets] + ["med_err_Bio-GO-SHIP", "med_d_granite_ref"]
        say(C[cols].sort_values("area_share", ascending=False).round(3).to_string())
        # concentration vs random draws by area
        say("  per set: clusters hit, effective number of clusters (exp entropy); random area draws of the same size: mean (5th-95th pct)")
        for s in sets:
            m = (T["set"] == s).to_numpy()
            n = m.sum()
            p = np.bincount(lab[m], minlength=k) / n
            eff = np.exp(-(p[p > 0] * np.log(p[p > 0])).sum())
            sims = []
            for _ in range(500):
                q = np.bincount(lab[: len(xr)][rng.choice(len(xr), n, p=w)], minlength=k) / n
                sims.append(np.exp(-(q[q > 0] * np.log(q[q > 0])).sum()))
            say(f"    {s:16s} n {n:5d}: hit {int((p > 0).sum()):2d} of {k}; effective {eff:5.2f}; "
                f"random {np.mean(sims):5.2f} ({np.percentile(sims, 5):.2f}-{np.percentile(sims, 95):.2f})")
        if a.ref == "x10":
            r = T[T["set"] == "reference"]
            say(f"  X10: area share by cluster within stratum (coastal / open tiles, area-weighted within each), and the season mix")
            cs = r.groupby([f"cl_k{k}", "stratum"])["w"].sum().unstack(fill_value=0)
            cs = cs / cs.sum()
            sm = r.groupby([f"cl_k{k}", "season"])["w"].sum().unstack(fill_value=0)[SEASONS]
            sm = sm.div(sm.sum(1), axis=0)
            Z = pd.concat([C[["area_share", "ratio", "n_Bio-GO-SHIP"]], cs.add_prefix("share_of_"), sm.add_prefix("season_")], axis=1)
            Z["n_external"] = C[[f"n_{s}" for s in sets if s != "Bio-GO-SHIP"]].sum(1)
            say(Z.sort_values("area_share", ascending=False).round(3).to_string())
            C = C.join(cs.add_prefix("share_of_")).join(sm.add_prefix("season_"))
            C.round(4).to_csv(OUT / f"clusters_k{k}.csv", index_label="cluster")
            for st in ("coastal", "open"):
                m = r["stratum"] == st
                say(f"  {st}: area share in clusters with ratio > 2 {r.loc[m & r[f'cl_k{k}'].map(C['ratio'] > 2), 'w'].sum() / r.loc[m, 'w'].sum():.3f}")
            # seasonal switching
            lab_r = r.set_index(["point_id", "season"])[f"cl_k{k}"]
            same_season = []
            for pid, gp in r.groupby("point_id"):
                for (_, x1), (_, x2) in combinations(gp[[f"cl_k{k}"]].itertuples(), 2):
                    same_season.append(x1 == x2)
            same_space = []
            for _, gp in r.groupby(["group", "season"]):
                v = gp[f"cl_k{k}"].to_numpy()
                same_space += [x1 == x2 for x1, x2 in combinations(v, 2)]
            say(f"  same cluster: same point, two seasons {np.mean(same_season):.3f} (pairs {len(same_season):,}); "
                f"same anchor and season, two points <= 250 km apart {np.mean(same_space):.3f} (pairs {len(same_space):,})")
            for st in ("coastal", "open"):
                rr = r[r["stratum"] == st]
                a1 = [x1 == x2 for _, gp in rr.groupby("point_id") for x1, x2 in combinations(gp[f"cl_k{k}"].to_numpy(), 2)]
                a2 = [x1 == x2 for _, gp in rr.groupby(["group", "season"]) for x1, x2 in combinations(gp[f"cl_k{k}"].to_numpy(), 2)]
                say(f"    {st}: two seasons {np.mean(a1):.3f}; two points, same overpass {np.mean(a2):.3f}")
        say(f"  share of ocean area in clusters with no Bio-GO-SHIP tile {C.loc[C['n_Bio-GO-SHIP'] == 0, 'area_share'].sum():.3f}; "
            f"with ratio > 2 {C.loc[C['ratio'] > 2, 'area_share'].sum():.3f}")

        say(f"\n3. Do clusters mark error? k = {k}; eta^2 of log10 state error between clusters, permutation p (1,000)")
        for s in sets + ["external (all)"]:
            m = (T["set"] != "reference") & (T["set"] != "Bio-GO-SHIP") if s == "external (all)" else (T["set"] == s)
            sub = T[m & T["err"].notna()]
            if len(sub) < 10:
                continue
            e2 = eta2(sub["log_err"], sub[f"cl_k{k}"])
            perm = [eta2(sub["log_err"], rng.permutation(sub[f"cl_k{k}"].to_numpy())) for _ in range(1000)]
            rho = spearmanr(sub["d_granite"], sub["err"])[0]
            say(f"    {s:16s} n {len(sub):4d}, clusters used {sub[f'cl_k{k}'].nunique():2d}: eta^2 {e2:.3f} "
                f"(permutation mean {np.mean(perm):.3f}, p {np.mean(np.array(perm) >= e2):.3f}); Spearman error vs d_granite {rho:.3f}")
        # cluster under-sampling vs cluster error (Bio-GO-SHIP LCO error; clusters with >= 5 BGS tiles)
        ok = C["n_Bio-GO-SHIP"] >= 5
        r1 = spearmanr(C.loc[ok, "ratio"], C.loc[ok, "med_err_Bio-GO-SHIP"])
        say(f"  per cluster (>= 5 Bio-GO-SHIP tiles, {ok.sum()} clusters): Spearman of under-sampling ratio with median "
            f"Bio-GO-SHIP LCO error {r1[0]:.3f} (p {r1[1]:.3f})")
        ex = T[(T["set"] != "reference") & (T["set"] != "Bio-GO-SHIP")].copy()
        ex["ratio"] = ex[f"cl_k{k}"].map(C["ratio"])
        fin = np.isfinite(ex["ratio"])
        r2 = spearmanr(ex.loc[fin, "ratio"], ex.loc[fin, "err"])
        say(f"  external tiles: Spearman of their cluster's under-sampling ratio with error {r2[0]:.3f} (n {fin.sum()}); "
            f"tiles in clusters with no Bio-GO-SHIP tile {(~fin).sum()}, their median error {ex.loc[~fin, 'err'].median():.4f} "
            f"vs others {ex.loc[fin, 'err'].median():.4f}")

    T.round(5).to_csv(OUT / "tiles.csv", index=False)
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")
    say(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
