#!/usr/bin/env python3
"""R110 (coverage project): how far does all-OSTIA SST move a Granite embedding? (X9 control)

The ocean reference tiles (X8) carry OSTIA - 0.142 K on every pixel; Bio-GO-SHIP training tiles carry SLSTR skin SST
with OSTIA only in gaps (sst_l4). X9 re-embedded the same tiles with all-OSTIA SST (embeddings_sst_ostia). Same tiles,
same rows: only the SST channel differs, so any difference is the SST source.

What is computed, for the 1,215 Bio-GO-SHIP model tiles (and the external sets' rows of R106):
 1. Shift = distance between a tile's sst_l4 and sst_ostia embedding: standardised 512-d (Bio-GO-SHIP scaler), the 32
    model PCs, and bio space (predicted state fractions, all-Bio-GO-SHIP state ridge). Compared with the tile's
    leave-cruise-out 5-NN distance (R106) and with its 5-NN distance to all other Bio-GO-SHIP tiles. Split by the
    sst_l4 tile's SST source (SLSTR-carrying vs already OSTIA-only, whose shift should be near 0).
 2. Detectability: can a classifier tell a tile's sst_l4 embedding from its sst_ostia one? Logistic and gradient
    boosting on the 32 PCs, 5 group folds by cruise (both versions of a tile in the same fold), out-of-fold AUC. AUC near
    0.5 = SST source invisible; near 1 = a domain classifier Bio-GO-SHIP vs reference would partly learn SST texture.
 3. Model effect, leave one cruise out (state ridge and KO ridge as R106): train sst_l4 / test sst_l4 (as now), train
    sst_l4 / test sst_ostia (what reference tiles meet), train sst_ostia / test sst_ostia (all-OSTIA throughout).
    Pooled R2 (states, few_shot_external.r2), median per-tile state RMSE, median KO R2 over KOs is not used: KO pooled R2.
 4. External sets (Bio-GO-SHIP model alone): shift per set; median state RMSE and d_bio with sst_l4 on both sides vs
    sst_ostia on both sides.

Outputs: data/results/coverage/sst_ostia_shift.csv (per Bio-GO-SHIP tile), summary_sst_ostia.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/sst_ostia_shift.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import main_model as mm  # noqa: E402
from coverage_error import knn_dist, state_coef  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "coverage"
EXT = REPO / "data" / "external"
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def paired_matrix(dirs_l4, dirs_o):
    """All-OSTIA embedding matrix stacked like the sst_l4 one; rows checked tile by tile."""
    out = []
    for a, b in zip(dirs_l4, dirs_o):
        ta, tb = pd.read_csv(a / "tile_embeddings.csv"), pd.read_csv(b / "tile_embeddings.csv")
        assert (ta["tile_id"].to_numpy() == tb["tile_id"].to_numpy()).all() and (ta["embedding_row"] == tb["embedding_row"]).all(), b
        out.append(np.load(b / "tile_embeddings.npy"))
    return np.vstack(out)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    emb, cr, unit = d["emb"], d["cr"], d["unit"]
    dirs_l4 = [REPO / "data" / "embeddings_sst_l4", REPO / "data" / "faire" / "embeddings_sst_l4"]
    dirs_o = [REPO / "data" / "embeddings_sst_ostia", REPO / "data" / "faire" / "embeddings_sst_ostia"]
    L4 = np.vstack([np.load(p / "tile_embeddings.npy") for p in dirs_l4])
    O = paired_matrix(dirs_l4, dirs_o)
    rows = unit["embedding_row"].to_numpy()
    assert np.allclose(L4[rows], emb), "embedding rows do not match main_model.setup"
    emb_o = O[rows]
    src = unit["sst_source"].fillna("none").astype(str).to_numpy()
    slstr = unit["sst_slstr_fraction"].fillna(0).to_numpy() > 0
    say(f"Bio-GO-SHIP model tiles: {len(emb)}; sst_l4 tile carries SLSTR pixels: {slstr.sum()}, OSTIA only: {(~slstr).sum()} "
        f"(sst_source: {pd.Series(src).value_counts().to_dict()})")

    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    S = W8.loc[[f"BGS|{t}" for t in unit.index]].to_numpy()
    xb, xo = feat(emb), feat(emb_o)
    pen = {"states": mm.ridge(xb, S, xb[:2], "cv", cr)[1], "KO": mm.ridge(xb, d["ya"], xb[:2], "cv", cr)[1]}
    xm, ym, B = state_coef(xb, S, pen["states"])
    bio_b, bio_o = (xb - xm) @ B, (xo - xm) @ B

    # 1. shift
    T = pd.DataFrame({"cruise": cr, "slstr": slstr, "sst_source": src,
                      "shift512": np.linalg.norm(sc.transform(emb) - sc.transform(emb_o), axis=1),
                      "shift32": np.linalg.norm(xb - xo, axis=1), "shift_bio": np.linalg.norm(bio_b - bio_o, axis=1),
                      "shift_state_rmse": np.sqrt(((bio_b - bio_o) ** 2).mean(1))}, index=unit.index)  # fmt: skip
    z = sc.transform(emb)
    for nm, sp in (("512", z), ("32", xb), ("bio", bio_b)):
        dd, _ = knn_dist(sp, sp, k=6)  # includes self at distance 0
        T[f"nn5_all_{nm}"] = dd * 6 / 5
    R106 = pd.read_csv(OUT / "tile_distance_error.csv")
    rb = R106[R106["set"] == "Bio-GO-SHIP"]
    # R106 rows are in cruise loop order; re-key by cruise then within-cruise order
    order = np.concatenate([np.flatnonzero(cr == c) for c in np.unique(cr)])
    for col, nm in (("d_raw512", "lco_512"), ("d_raw32", "lco_32"), ("d_bio", "lco_bio")):
        v = np.empty(len(cr))
        v[order] = rb[col].to_numpy()
        T[nm] = v
    T.round(5).to_csv(OUT / "sst_ostia_shift.csv")
    say("\n1. Shift between a tile's sst_l4 and sst_ostia embedding (median; ratio = shift / the tile's own neighbour distance)")
    t = []
    for lab, m in (("all", np.ones(len(T), bool)), ("SLSTR-carrying", slstr), ("OSTIA-only already", ~slstr)):
        g = T[m]
        t.append({"tiles": lab, "n": len(g), "shift512": g["shift512"].median(), "/nn5_all_512": (g["shift512"] / g["nn5_all_512"]).median(),
                  "/lco_512": (g["shift512"] / g["lco_512"]).median(), "shift32": g["shift32"].median(),
                  "/nn5_all_32": (g["shift32"] / g["nn5_all_32"]).median(), "shift_bio": g["shift_bio"].median(),
                  "/nn5_all_bio": (g["shift_bio"] / g["nn5_all_bio"]).median(), "/lco_bio": (g["shift_bio"] / g["lco_bio"]).median(),
                  "state_rmse_shift": g["shift_state_rmse"].median(), "p90_/lco_bio": (g["shift_bio"] / g["lco_bio"]).quantile(0.9)})  # fmt: skip
    say(pd.DataFrame(t).round(3).to_string(index=False))
    say("Share of SLSTR-carrying tiles whose bio shift exceeds their leave-cruise-out bio distance: "
        f"{(T.loc[slstr, 'shift_bio'] > T.loc[slstr, 'lco_bio']).mean():.3f}; 512-d: {(T.loc[slstr, 'shift512'] > T.loc[slstr, 'lco_512']).mean():.3f}")
    say("Mean predicted state fraction change (ostia - l4), SLSTR-carrying tiles: "
        + ", ".join(f"{c} {v:+.4f}" for c, v in zip(W8.columns, (bio_o - bio_b)[slstr].mean(0))))

    # 2. detectability
    say("\n2. Can a classifier tell sst_l4 from sst_ostia embeddings of the same tiles? (out-of-fold AUC, 5 folds by cruise)")
    for lab, m in (("all tiles", np.ones(len(T), bool)), ("SLSTR-carrying", slstr)):
        X = np.vstack([xb[m], xo[m]])
        y = np.r_[np.ones(m.sum()), np.zeros(m.sum())]
        g = np.r_[cr[m], cr[m]]
        for nm, mk in (("logistic", lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=3000))),
                       ("boosting", lambda: HistGradientBoostingClassifier(max_depth=3, max_iter=200, learning_rate=0.05, random_state=0))):  # fmt: skip
            p = np.zeros(len(X))
            for tr, te in GroupKFold(n_splits=5).split(X, y, g):
                p[te] = mk().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
            say(f"  {lab:15s} {nm:9s}: AUC {roc_auc_score(y, p):.3f}")
    Xb_bio, Xo_bio = bio_b[slstr], bio_o[slstr]
    X = np.vstack([Xb_bio, Xo_bio])
    y = np.r_[np.ones(slstr.sum()), np.zeros(slstr.sum())]
    g = np.r_[cr[slstr], cr[slstr]]
    p = np.zeros(len(X))
    for tr, te in GroupKFold(n_splits=5).split(X, y, g):
        p[te] = HistGradientBoostingClassifier(max_depth=3, max_iter=200, learning_rate=0.05, random_state=0).fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    say(f"  SLSTR-carrying, bio space (8 predicted fractions), boosting: AUC {roc_auc_score(y, p):.3f}")

    # 3. model effect, leave one cruise out
    say("\n3. Leave-one-cruise-out skill (state pooled R2, median per-tile state RMSE, KO pooled R2)")
    feat_o_sc = StandardScaler().fit(emb_o)
    pca_o = PCA(n_components=64, random_state=0).fit(feat_o_sc.transform(emb_o))
    xoo = pca_o.transform(feat_o_sc.transform(emb_o))[:, :32]
    pen_o = {"states": mm.ridge(xoo, S, xoo[:2], "cv", cr)[1], "KO": mm.ridge(xoo, d["ya"], xoo[:2], "cv", cr)[1]}
    Y = {"states": S, "KO": d["ya"]}
    for lab, xtr_all, xte_all, pn in (("train l4, test l4 (as now)", xb, xb, pen), ("train l4, test ostia", xb, xo, pen),
                                      ("train ostia, test ostia", xoo, xoo, pen_o)):  # fmt: skip
        P = {t: np.zeros_like(Y[t]) for t in Y}
        for c in np.unique(cr):
            te, tr = cr == c, cr != c
            for t in Y:
                P[t][te] = fs.wridge(xtr_all[tr], Y[t][tr], xte_all[te], pn[t])
        rm = np.sqrt(((S - P["states"]) ** 2).mean(1))
        say(f"  {lab:28s}: states R2 {fs.r2(S, P['states']):.4f}, median state RMSE {np.median(rm):.4f}; "
            f"KO R2 {fs.r2(Y['KO'], P['KO']):.4f}; within-cruise state R2 "
            f"{fs.r2(fs.centre(S, cr), fs.centre(P['states'], cr)):.4f}")

    # 4. external sets
    say("\n4. External sets (Bio-GO-SHIP model alone): shift, and error / distance with sst_l4 vs sst_ostia on both sides")
    xm_o, _, B_o = state_coef(xoo, S, pen_o["states"])
    bio_oo = (xoo - xm_o) @ B_o
    feat_oo = lambda e: pca_o.transform(feat_o_sc.transform(e))[:, :32]  # noqa: E731
    for st, lab in fs.SETS.items():
        D = fs.load_set(st, lab, d["kos"], feat, W8)
        r = D["meta"]["date"].astype(int).to_numpy()
        E4 = np.load(EXT / st / "embeddings_sst_l4" / "tile_embeddings.npy")[r]
        Eo = paired_matrix([EXT / st / "embeddings_sst_l4"], [EXT / st / "embeddings_sst_ostia"])[r]
        names = np.array([lab if st != "jgi_flinkstrom" else ("Monterey Bay" if s == "JGI_MontereyBay" else "JGI other sites") for s in D["meta"]["section"]])
        x4, xe_o, xee = feat(E4), feat(Eo), feat_oo(Eo)
        p4 = fs.wridge(xb, S, x4, pen["states"])
        po = fs.wridge(xoo, S, xee, pen_o["states"])
        d4 = knn_dist(bio_b, (x4 - xm) @ B)[0]
        do = knn_dist(bio_oo, (xee - xm_o) @ B_o)[0]
        sh = np.linalg.norm(((x4 - xm) @ B) - ((xe_o - xm) @ B), axis=1)
        for s in np.unique(names):
            k = names == s
            say(f"  {s:16s} n {k.sum():3d}: bio shift median {np.median(sh[k]):.4f} (Bio-GO-SHIP SLSTR tiles "
                f"{T.loc[slstr, 'shift_bio'].median():.4f}); state RMSE l4 {np.median(np.sqrt(((D['states'][k] - p4[k]) ** 2).mean(1))):.4f} "
                f"-> ostia {np.median(np.sqrt(((D['states'][k] - po[k]) ** 2).mean(1))):.4f}; d_bio l4 {np.median(d4[k]):.4f} "
                f"-> ostia {np.median(do[k]):.4f}")
    (OUT / "summary_sst_ostia.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
