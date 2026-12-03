#!/usr/bin/env python3
"""R108 (coverage project): can a classifier flag high-error tiles from how unfamiliar the water looks?

Rows: the 1,404 tiles / rows of R106-R107 (data/results/coverage/tile_distance_error_offset.csv, scripts/coverage_offset.py),
same order. One EMO BON row without an offset is dropped in the offset-removed version.

Features (all log-transformed, then standardised inside each training fold):
  d_bio      mean distance to the 5 nearest training tiles in predicted-state space (R106)
  d_raw512   the same on the standardised 512-d Granite embedding (R106)
  recon      novelty: squared reconstruction error of the tile's embedding from the training tiles' first 32 principal
             components (scaler and PCA fitted on the training tiles only: for a Bio-GO-SHIP tile, the other 12 cruises;
             for an external tile, all 1,215 Bio-GO-SHIP tiles), mean over the 512 standardised dimensions. Large =
             embedding directions the training tiles do not span.
Label: high error = error above the 75th percentile of the Bio-GO-SHIP leave-cruise-out error of the same version
  (states RMSE or KO MSE; raw, or with the mean offset removed as in R107).
Classifier: logistic regression (sklearn, C = 1). Leave one unit out, unit = one Bio-GO-SHIP cruise (13) or one external
  set (Tara Pacific, EMO BON, Monterey Bay, JGI other sites): the model never sees the unit it scores, so it cannot learn
  "this is EMO BON".
Scores: AUC within each held-out unit (when it has >= 3 rows of each class); median over the 13 cruises; pooled AUC over
  all held-out predictions, and over the external rows only; mean predicted P(high) vs observed high share per set.
  Single features are also scored without fitting (AUC of the raw feature value), as the reference.

Outputs: data/results/coverage/error_classifier_{auc.csv,predictions.csv}, summary_error_classifier.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_error_classifier.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import main_model as mm  # noqa: E402
import sst_variant as sv  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / ("coverage" + sv.SUFFIX)
EXT = REPO / "data" / "external"
ORDER = ["Bio-GO-SHIP", "Tara Pacific", "JGI other sites", "EMO BON", "Monterey Bay"]
FEATS = {"d_bio": ["d_bio"], "d_raw512": ["d_raw512"], "recon": ["recon"], "d_bio + d_raw512": ["d_bio", "d_raw512"],
         "all three": ["d_bio", "d_raw512", "recon"]}  # fmt: skip
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def recon_error(train, test, k=32):
    sc = StandardScaler().fit(train)
    p = PCA(n_components=k, random_state=0).fit(sc.transform(train))
    z = sc.transform(test)
    return ((z - p.inverse_transform(p.transform(z))) ** 2).mean(1)


def auc(y, s):
    return roc_auc_score(y, s) if min(y.sum(), (~y).sum()) >= 3 else np.nan


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    emb, cr = d["emb"], d["cr"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731

    rec = np.zeros(len(emb))
    for c in np.unique(cr):
        rec[cr == c] = recon_error(emb[cr != c], emb[cr == c])
    recs = [rec]
    for st, lab in fs.SETS.items():
        D = fs.load_set(st, lab, d["kos"], feat, W8)
        E = sv.ext_embeddings(EXT, st)[D["meta"]["date"].astype(int).to_numpy()]
        recs.append(recon_error(emb, E))
    R = pd.read_csv(OUT / "tile_distance_error_offset.csv")
    R["recon"] = np.concatenate(recs)
    assert len(R) == sum(map(len, recs))
    R["unit"] = np.where(R["set"] == "Bio-GO-SHIP", "BGS " + R["group"].astype(str), R["set"])
    pd.set_option("display.width", 250)
    say("Novelty (reconstruction error from the training tiles' 32 PCs), median per set: "
        + ", ".join(f"{s} {R.loc[R['set'] == s, 'recon'].median():.3f}" for s in ORDER))

    rows, preds = [], []
    for err in ("rmse_states", "rmse_states_off", "err_ko", "err_ko_off"):
        Q = R[R[err].notna()].reset_index(drop=True)
        thr = np.percentile(Q.loc[Q["set"] == "Bio-GO-SHIP", err], 75)
        y = (Q[err] > thr).to_numpy()
        X = np.log(Q[["d_bio", "d_raw512", "recon"]])
        units = Q["unit"].to_numpy()
        say(f"\n{err}: high = above {thr:.4f} (Bio-GO-SHIP 75th pct). Observed high share: "
            + ", ".join(f"{s} {y[Q['set'].to_numpy() == s].mean():.2f}" for s in ORDER))
        for fname, cols in FEATS.items():
            p = np.zeros(len(Q))
            coefs = []
            for u in np.unique(units):
                te = units == u
                m = make_pipeline(StandardScaler(), LogisticRegression(C=1.0)).fit(X.loc[~te, cols], y[~te])
                p[te] = m.predict_proba(X.loc[te, cols])[:, 1]
                coefs.append(m[-1].coef_[0])
            raw_score = X[cols[0]].to_numpy() if len(cols) == 1 else None
            r = {"error": err, "features": fname, "coef_mean": np.round(np.mean(coefs, 0), 2).tolist()}
            within = [auc(y[units == u], p[units == u]) for u in np.unique(units[(Q["set"] == "Bio-GO-SHIP").to_numpy()])]
            r["bgs_within_cruise_median"] = np.nanmedian(within)
            r["bgs_cruises_scored"] = int(np.sum(~np.isnan(within)))
            for s in ORDER[1:]:
                k = (Q["set"] == s).to_numpy()
                r[f"auc_{s}"] = auc(y[k], p[k])
            ex = (Q["set"] != "Bio-GO-SHIP").to_numpy()
            r["auc_pooled_all"] = roc_auc_score(y, p)
            r["auc_pooled_external"] = auc(y[ex], p[ex])
            for s in ORDER:
                k = (Q["set"] == s).to_numpy()
                r[f"meanP_{s}"] = p[k].mean()
            if raw_score is not None:
                r["auc_pooled_all_nofit"] = roc_auc_score(y, raw_score)
            rows.append(r)
            if fname == "all three":
                preds.append(Q[["set", "group", "unit"]].assign(error=err, high=y, p_high=p))
    A = pd.DataFrame(rows)
    A.round(4).to_csv(OUT / "error_classifier_auc.csv", index=False)
    pd.concat(preds).round(4).to_csv(OUT / "error_classifier_predictions.csv", index=False)
    for err in A["error"].unique():
        a = A[A["error"] == err].set_index("features")
        say(f"\n{err}: AUC (held-out unit). BGS = median within-cruise AUC over cruises with >= 3 of each class; "
            "external columns = AUC within that set (nan if fewer than 3 of a class)")
        cols = ["bgs_within_cruise_median", "bgs_cruises_scored", *[f"auc_{s}" for s in ORDER[1:]], "auc_pooled_all", "auc_pooled_external",
                "auc_pooled_all_nofit", "coef_mean"]  # fmt: skip
        say(a[cols].round(3).to_string())
        say("Mean predicted P(high), 'all three' model, vs observed high share: "
            + ", ".join(f"{s} {a.loc['all three', f'meanP_{s}']:.2f}" for s in ORDER))
    (OUT / "summary_error_classifier.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
