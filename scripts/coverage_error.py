#!/usr/bin/env python3
"""R106 (exploratory, for the next paper): does prediction error grow with distance from the sampled embedding space?

Part 1 of the sampling-design question (the ocean-wide reference draw needs new tiles; see CLUSTER.md X8).
Uses the existing embeddings only.

Distance of a tile to the training set, in three spaces:
  raw32   Euclidean on the 32 Granite PCs (standardised embedding -> PCA, as the model inputs)
  raw512  Euclidean on the standardised 512-d embedding
  bio     Euclidean on the predicted joint k = 8 state fractions (the PC directions the state model uses: the ridge
          coefficients project the PCs onto the 8 states); fitted on the same training set as the prediction
Distance = mean distance to the 5 nearest training tiles (k = 1 reported too).

Error per tile: states = sum over the 8 states of (observed - predicted)^2; KO = mean over the 3,933 KO CLR columns.
  Bio-GO-SHIP: leave one cruise out (training set = the other 12 cruises).
  External sets: the Bio-GO-SHIP model alone (n = 0), training set = all Bio-GO-SHIP tiles.
Tests: Spearman rho of distance vs error, pooled and within cruise (Bio-GO-SHIP); error by distance quintile;
distance distributions per external set relative to Bio-GO-SHIP's leave-cruise-out distances.

Outputs: data/results/coverage/{tile_distance_error.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_error.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import main_model as mm  # noqa: E402
import sst_variant as sv  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / ("coverage" + sv.SUFFIX)
EXT = REPO / "data" / "external"
K = 5
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def knn_dist(train, test, k=K):
    nn = NearestNeighbors(n_neighbors=k).fit(train)
    d, _ = nn.kneighbors(test)
    return d.mean(1), d[:, 0]


def state_coef(x, y, alpha):
    """Projection matrix of the ridge (centred): predicted states = ym + (x - xm) @ coef."""
    xm, ym = x.mean(0), y.mean(0)
    u, s, vt = np.linalg.svd(x - xm, full_matrices=False)
    coef = vt.T @ (s[:, None] / (s[:, None] ** 2 + alpha[None, :]) * (u.T @ (y - ym)))
    return xm, ym, coef


def partial(df, a, b, c):
    """Spearman partial correlation of a and b given c (Pearson on ranks, c regressed out)."""
    r = df[[a, b, c]].rank().to_numpy()
    res = [r[:, j] - np.polyval(np.polyfit(r[:, 2], r[:, j], 1), r[:, 2]) for j in (0, 1)]
    return np.corrcoef(*res)[0, 1]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, emb, cr, unit = d["kos"], d["emb"], d["cr"], d["unit"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    z512 = lambda e: sc.transform(e)  # noqa: E731
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    Y = {"KO": d["ya"], "states": W8.loc[[f"BGS|{t}" for t in unit.index]].to_numpy()}
    pen = {t: mm.ridge(xb, Y[t], xb[:2], "cv", cr)[1] for t in Y}
    zb = z512(emb)

    rows = []
    # Bio-GO-SHIP, leave one cruise out
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        ps = fs.wridge(xb[tr], Y["states"][tr], xb[te], pen["states"])
        pk = fs.wridge(xb[tr], Y["KO"][tr], xb[te], pen["KO"])
        xm, ym, B = state_coef(xb[tr], Y["states"][tr], pen["states"])
        bio_tr, bio_te = (xb[tr] - xm) @ B, (xb[te] - xm) @ B
        d32, d32_1 = knn_dist(xb[tr], xb[te])
        d512, _ = knn_dist(zb[tr], zb[te])
        dbio, dbio_1 = knn_dist(bio_tr, bio_te)
        c32, cbio = np.linalg.norm(xb[te] - xm, axis=1), np.linalg.norm(bio_te, axis=1)
        u = unit[te]
        for i in range(te.sum()):
            rows.append({"set": "Bio-GO-SHIP", "group": c, "lat": u["sample_lat"].iloc[i], "lon": u["sample_lon"].iloc[i],
                         "d_raw32": d32[i], "d_raw32_k1": d32_1[i], "d_raw512": d512[i], "d_bio": dbio[i], "d_bio_k1": dbio_1[i],
                         "c_raw32": c32[i], "c_bio": cbio[i], "err_states": ((Y["states"][te][i] - ps[i]) ** 2).sum(), "err_ko": ((Y["KO"][te][i] - pk[i]) ** 2).mean()})  # fmt: skip

    # external sets: Bio-GO-SHIP model alone, training set = all Bio-GO-SHIP tiles
    xm, ym, B = state_coef(xb, Y["states"], pen["states"])
    bio_b = (xb - xm) @ B
    for st, lab in fs.SETS.items():
        D = fs.load_set(st, lab, kos, feat, W8)
        E = sv.ext_embeddings(EXT, st)[D["meta"]["date"].astype(int).to_numpy()]
        ps = fs.wridge(xb, Y["states"], D["x"], pen["states"])
        pk = fs.wridge(xb, Y["KO"], D["x"], pen["KO"])
        d32, d32_1 = knn_dist(xb, D["x"])
        d512, _ = knn_dist(zb, z512(E))
        dbio, dbio_1 = knn_dist(bio_b, (D["x"] - xm) @ B)
        c32, cbio = np.linalg.norm(D["x"] - xm, axis=1), np.linalg.norm((D["x"] - xm) @ B, axis=1)
        for i, m in D["meta"].iterrows():
            name = lab if st != "jgi_flinkstrom" else ("Monterey Bay" if m["section"] == "JGI_MontereyBay" else "JGI other sites")
            rows.append({"set": name, "group": m["section"], "fraction": m["fraction"], "d_raw32": d32[i], "d_raw32_k1": d32_1[i],
                         "d_raw512": d512[i], "d_bio": dbio[i], "d_bio_k1": dbio_1[i],
                         "c_raw32": c32[i], "c_bio": cbio[i], "err_states": ((D["states"][i] - ps[i]) ** 2).sum(), "err_ko": ((D["KO"][i] - pk[i]) ** 2).mean()})  # fmt: skip
    R = pd.DataFrame(rows)
    R.round(5).to_csv(OUT / "tile_distance_error.csv", index=False)

    pd.set_option("display.width", 250)
    dists = ["d_raw32", "d_raw512", "d_bio", "d_raw32_k1", "d_bio_k1"]
    b = R[R["set"] == "Bio-GO-SHIP"]
    say(f"Bio-GO-SHIP, leave one cruise out ({len(b)} tiles, 13 cruises): Spearman rho of distance vs error")
    t = []
    for dcol in dists:
        for e in ("err_states", "err_ko"):
            within = [spearmanr(g[dcol], g[e])[0] for _, g in b.groupby("group") if len(g) >= 10]
            cm = b.groupby("group")[[dcol, e]].mean()
            t.append({"distance": dcol, "error": e, "rho_pooled": spearmanr(b[dcol], b[e])[0],
                      "rho_within_cruise_median": np.median(within), "n_cruises_positive": int(np.sum(np.array(within) > 0)),
                      "rho_cruise_means_13": spearmanr(cm[dcol], cm[e])[0]})  # fmt: skip
    say(pd.DataFrame(t).round(3).to_string(index=False))
    say("\nBio-GO-SHIP: median error by distance quintile (pooled)")
    for dcol in ("d_raw32", "d_bio"):
        q = pd.qcut(b[dcol], 5, labels=[f"Q{i}" for i in range(1, 6)])
        say(f"{dcol}:\n" + b.groupby(q, observed=True)[[dcol, "err_states", "err_ko"]].median().round(4).to_string())
    say("\nCruise means (leave-cruise-out distance to the other 12 cruises):")
    say(b.groupby("group")[["d_raw32", "d_bio", "err_states", "err_ko"]].mean().sort_values("d_raw32").round(4).to_string())

    say("\nDistance to Bio-GO-SHIP and error per set (medians; external = Bio-GO-SHIP model alone; Bio-GO-SHIP = cruise held out)")
    order = ["Bio-GO-SHIP", "Tara Pacific", "JGI other sites", "EMO BON", "Monterey Bay"]
    M = R.groupby("set")[["d_raw32", "d_raw512", "d_bio", "err_states", "err_ko"]].median().reindex(order)
    for dcol in ("d_raw32", "d_bio"):
        M[f"{dcol}_pct_of_bgs"] = [100 * (R[R["set"] == s][dcol].median() > b[dcol]).mean() for s in order]
    M["n"] = R.groupby("set").size().reindex(order)
    say(M.round(4).to_string())
    say("(d_*_pct_of_bgs: share of Bio-GO-SHIP leave-cruise-out tiles closer to training than the set's median tile)")
    x = R[R["set"] != "Bio-GO-SHIP"]
    say("\nExternal rows pooled (n = %d): Spearman rho of distance vs error" % len(x))
    for dcol in dists:
        say(f"  {dcol}: states {spearmanr(x[dcol], x['err_states'])[0]:.3f}, KO {spearmanr(x[dcol], x['err_ko'])[0]:.3f}; "
            "within set: " + ", ".join(f"{s} {spearmanr(g[dcol], g['err_states'])[0]:.2f}/{spearmanr(g[dcol], g['err_ko'])[0]:.2f}"
                                       for s, g in x.groupby('set')))  # fmt: skip
    say(f"\nraw32 vs bio distance, Spearman rho: Bio-GO-SHIP {spearmanr(b['d_raw32'], b['d_bio'])[0]:.3f}; "
        f"external {spearmanr(x['d_raw32'], x['d_bio'])[0]:.3f}")
    say("\nCoverage or extremeness? Partial Spearman rho of kNN distance vs error, controlling for the distance from the "
        "training centroid (c_*, same space); Bio-GO-SHIP leave-cruise-out | external pooled")
    for dcol, ccol in (("d_raw32", "c_raw32"), ("d_bio", "c_bio")):
        for e in ("err_states", "err_ko"):
            say(f"  {dcol} | {ccol}, {e}: rho(d, err) {spearmanr(b[dcol], b[e])[0]:.3f}, rho(centroid, err) "
                f"{spearmanr(b[ccol], b[e])[0]:.3f}, rho(d, centroid) {spearmanr(b[dcol], b[ccol])[0]:.3f}, partial "
                f"{partial(b, dcol, e, ccol):.3f} | external partial {partial(x, dcol, e, ccol):.3f}")
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
