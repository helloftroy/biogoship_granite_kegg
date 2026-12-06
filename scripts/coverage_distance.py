#!/usr/bin/env python3
"""Coverage project: continuous Granite distance to Bio-GO-SHIP, calibrated to expected error (R116). No clusters.

Decision (user, 2026-12-05, after R115): clusters dropped (silhouette 0.37 = broad regimes, not states; cluster
under-sampling does not track Bio-GO-SHIP's own error). Coverage is measured by one continuous quantity throughout.

Space: StandardScaler + PCA fitted on the X10 seasonal reference tiles (round 1 so far; scripts/granite_cluster_check.py
--ref x10 loader: one tile per point and season, area weights), 32 PCs. Bio-GO-SHIP (1,215) and external tiles projected.
d = mean Euclidean distance to the 5 nearest Bio-GO-SHIP tiles in this space; for Bio-GO-SHIP itself, leave one cruise
out (to the tiles of the other cruises), which is the reference distribution: p90 = its 90th percentile.
Beyond p90 = farther from Bio-GO-SHIP than 90% of held-out Bio-GO-SHIP tiles are from the rest.

Error: sum of squared errors over the 8 joint NMF state fractions (as coverage_error.py); Bio-GO-SHIP leave-cruise-out,
external sets with the Bio-GO-SHIP model alone (zero-shot).
Calibration: expected error(d) = isotonic (increasing) fit of log10 error on d over the Bio-GO-SHIP leave-cruise-out
tiles, held flat beyond the last Bio-GO-SHIP distance (understates far tiles). Checked on the external sets: Spearman of
expected vs observed, median observed / expected per set (sets carry an offset, R107).

Outputs: data/results/coverage_reference/distance_x10_ostia/{tiles.csv (all tiles: set, lat, lon, stratum, season,
coast_km, d, beyond_p90, err, exp_err), calibration.csv, summary.txt}
Usage: BGS_SST=ostia OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_distance.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.isotonic import IsotonicRegression
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts"), str(REPO / "figures")]
import few_shot_external as fs  # noqa: E402
import granite_cluster_check as gc  # noqa: E402
import main_model as mm  # noqa: E402
import sst_variant as sv  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "coverage_reference" / ("distance_x10" + sv.SUFFIX)
N_PC, K_NN = 32, 5
say = gc.say


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, emb, cr, unit = d["kos"], d["emb"], d["cr"], d["unit"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    S = W8.loc[[f"BGS|{t}" for t in unit.index]].to_numpy()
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

    R, ER, w = gc.load_x10()
    sc = StandardScaler().fit(ER)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(ER))
    g = lambda e: pca.transform(sc.transform(e))[:, :N_PC]  # noqa: E731
    xr, xb, xe = g(ER), g(emb), g(np.vstack(ext["_E"].to_numpy()))

    db = np.zeros(len(xb))
    for c in np.unique(cr):
        te = cr == c
        db[te] = NearestNeighbors(n_neighbors=K_NN).fit(xb[~te]).kneighbors(xb[te])[0].mean(1)
    nb = NearestNeighbors(n_neighbors=K_NN).fit(xb)
    dr, de = nb.kneighbors(xr)[0].mean(1), nb.kneighbors(xe)[0].mean(1)
    p50, p90 = np.percentile(db, [50, 90])

    iso = IsotonicRegression(increasing=True, out_of_bounds="clip").fit(db, np.log10(err_b))
    expect = lambda x: 10 ** iso.predict(x)  # noqa: E731
    grid = np.linspace(db.min(), db.max(), 60)
    pd.DataFrame({"d": grid, "expected_err": expect(grid)}).round(5).to_csv(OUT / "calibration.csv", index=False)
    say(f"Granite space fitted on {len(xr):,} X10 tiles; Bio-GO-SHIP leave-cruise-out d: quartiles "
        f"{np.round(np.percentile(db, [25, 50, 75]), 3).tolist()}, p90 {p90:.3f}")
    say(f"Calibration (isotonic, log10 error on d, Bio-GO-SHIP LCO): expected error at the BGS median d {expect([p50])[0]:.4f}, "
        f"at p90 {expect([p90])[0]:.4f}, at the BGS max d ({db.max():.2f}, held flat beyond) {expect([db.max()])[0]:.4f}; "
        f"observed BGS median error {np.median(err_b):.4f}")
    say(f"  Bio-GO-SHIP: Spearman d vs error {spearmanr(db, err_b)[0]:.3f}; median error beyond p90 {np.median(err_b[db > p90]):.4f} "
        f"vs within {np.median(err_b[db <= p90]):.4f}")
    ext["d"], ext["exp_err"] = de, expect(de)
    say("External sets (zero-shot error of the Bio-GO-SHIP model): n, median d, share beyond p90, median observed and expected error, "
        "observed / expected, Spearman(d, error)")
    for s, gx in list(ext.groupby("set")) + [("all external", ext)]:
        say(f"  {s:16s} n {len(gx):3d}: d {gx['d'].median():6.2f}; beyond p90 {np.mean(gx['d'] > p90):.3f}; err {gx['err'].median():.4f} "
            f"vs expected {gx['exp_err'].median():.4f} (ratio {gx['err'].median() / gx['exp_err'].median():.2f}); "
            f"rho {spearmanr(gx['d'], gx['err'])[0]:.3f}")
    say(f"  all external: Spearman expected vs observed {spearmanr(ext['exp_err'], ext['err'])[0]:.3f}; median error beyond p90 "
        f"{ext.loc[ext['d'] > p90, 'err'].median():.4f} (n {(ext['d'] > p90).sum()}) vs within {ext.loc[ext['d'] <= p90, 'err'].median():.4f} "
        f"(n {(ext['d'] <= p90).sum()})")

    P = pd.read_csv(EXT / "seasonal_reference" / "points.csv").set_index("point_id")
    T = pd.concat([
        pd.DataFrame({"set": "reference", "point_id": R["point_id"], "lat": R["lat"], "lon": R["lon"], "stratum": R["stratum"],
                      "season": R["season"], "coast_km": R["point_id"].map(P["coast_km"]), "w": w / w.sum(), "d": dr, "err": np.nan}),
        pd.DataFrame({"set": "Bio-GO-SHIP", "point_id": cr, "lat": unit["sample_lat"].to_numpy(), "lon": unit["sample_lon"].to_numpy(),
                      "d": db, "err": err_b}),
        ext[["set", "group", "d", "err"]].rename(columns={"group": "point_id"}),
    ], ignore_index=True)  # fmt: skip
    T["beyond_p90"] = T["d"] > p90
    T["exp_err"] = expect(T["d"].to_numpy())
    T.round(5).to_csv(OUT / "tiles.csv", index=False)

    r = T[T["set"] == "reference"].copy()
    wsum = lambda x: (x["beyond_p90"] * x["w"]).sum() / x["w"].sum()  # noqa: E731
    say(f"\nX10 tiles beyond p90: {r['beyond_p90'].mean():.3f} of tiles; area-weighted {wsum(r):.3f}; area-weighted median expected error "
        f"{gc_wq(r['exp_err'].to_numpy(), r['w'].to_numpy(), 0.5):.4f}")
    for st, x in r.groupby("stratum"):
        say(f"  {st}: beyond p90 {x['beyond_p90'].mean():.3f}; median d {x['d'].median():.3f}; median expected error {x['exp_err'].median():.4f}")
    r["cb"] = pd.cut(r["coast_km"], [0, 10, 25, 50, 100, 300, 1000, 5000])
    say("By distance to the coast (km): tiles, share beyond p90, median expected error")
    say(r.groupby("cb", observed=True).agg(n=("d", "size"), beyond=("beyond_p90", "mean"), exp_err=("exp_err", "median")).round(4).to_string())
    r["band"] = pd.cut(r["lat"].abs(), [0, 23.5, 40, 70, 90], labels=["0-23.5", "23.5-40", "40-70", "70-90"])
    r["hemi"] = np.where(r["lat"] >= 0, "N", "S")
    say("Share beyond p90 by latitude band, hemisphere and season:")
    say(r.pivot_table(index=["band", "hemi"], columns="season", values="beyond_p90", aggfunc="mean", observed=True)[gc.SEASONS].round(3).to_string())
    say("... by stratum and season:")
    say(r.pivot_table(index="stratum", columns="season", values="beyond_p90", aggfunc="mean")[gc.SEASONS].round(3).to_string())
    (OUT / "summary.txt").write_text("\n".join(gc.LOG) + "\n")
    say(f"Wrote {OUT}")


def gc_wq(x, w, q):
    o = np.argsort(x)
    c = np.cumsum(w[o]) / w.sum()
    return x[o][min(np.searchsorted(c, q), len(x) - 1)]


if __name__ == "__main__":
    main()
