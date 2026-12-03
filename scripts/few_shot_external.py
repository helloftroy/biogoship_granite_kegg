#!/usr/bin/env python3
"""R94: how many local samples does the model need? n tiles of an external set are added to the Bio-GO-SHIP training,
the rest of the set is predicted.

Training as R90 (1,215 Bio-GO-SHIP tiles, technical part removed in-sample, Granite -> StandardScaler + PCA(64) fitted
on Bio-GO-SHIP -> 32 PCs, ridge with the per-column penalty chosen by leave-cruise-out on Bio-GO-SHIP; the penalty is
held fixed when local tiles are added). External tiles as R90 (best tile per sample; tile + filter fraction rows).
Targets:
  KO      3,933 KO CLRs (cov50)
  states  the eight joint NMF state fractions (R93, k = 8; Bio-GO-SHIP and external rows from weights_k8.csv);
          'new state' = the joint state at home in the set (c8 upwelling Roseobacter for Monterey Bay, c6 European
          coastal for EMO BON); Tara has none
Methods (n local training tiles L, the rest T):
  Bio-GO-SHIP only      the R90 model, no local tiles (n = 0)
  offset                Bio-GO-SHIP model + the mean residual of the n local tiles (a set-wide calibration)
  pooled + offset       ridge on Bio-GO-SHIP + L, then + the mean residual of L under that model
  pooled x10 + offset   as pooled, L weighted 10 each
  local mean (null)     the mean of L for every tile of T: what n samples give without Granite
  local ridge           ridge on L only (Granite PCs as above), penalty per column by GCV (RidgeCV), n >= 3
  BGS + local ridge     the Bio-GO-SHIP prediction + a ridge on L's residuals (penalty by GCV): the Bio-GO-SHIP
                        map corrected locally, shrunk back to it when L is small; n >= 3
  Offsets and the local mean are per filter fraction for EMO BON.
Designs (n = number of dates, at most the set size - 5):
  Monterey Bay (JGI, 38 tiles): random n in {1, 2, 3, 5, 10, 20, 30}, 50 repeats; also chronological (first n tiles in
    time train, later tiles test)
  EMO BON (63 rows, 11 stations, 1-4 dates each): (a) random n dates over the set, set-wide offset; (b) m dates per
    station in {1, 2} (both fractions of a date), offset and null per station x fraction, test = that station's other
    dates; 50 repeats
  Tara Pacific (79 tiles): random n, as Monterey
Scores on T, pooled over columns: R2 against the mean of T (raw: level + spread + pattern), median per-column r, and
for (b) R2 after centring within station (does the model track time within a station).

Outputs: data/results/few_shot/{scores.csv (per repeat), summary.csv (medians), summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/few_shot_external.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
import sst_variant as sv  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "few_shot"
SETS = {"emo_bon": "EMO BON", "jgi_flinkstrom": "JGI", "tara_pacific": "Tara Pacific"}
NEW_STATE = {"jgi_flinkstrom": "c8", "emo_bon": "c6"}
NS = [1, 2, 3, 5, 10, 20, 30]
ALPHAS_L = np.logspace(-2, 5, 30)
REPS = 50
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def wridge(x, y, xte, alpha, w=None):
    """Ridge with a per-column penalty (alpha: columns), optional row weights; intercept unpenalised."""
    w = np.ones(len(x)) if w is None else w
    xm, ym = np.average(x, 0, w), np.average(y, 0, w)
    sw = np.sqrt(w)[:, None]
    u, s, vt = np.linalg.svd(sw * (x - xm), full_matrices=False)
    uty = u.T @ (sw * (y - ym))
    coef = vt.T @ (s[:, None] / (s[:, None] ** 2 + alpha[None, :]) * uty)
    return ym + (xte - xm) @ coef


def r2(o, p):
    return 1 - ((o - p) ** 2).sum() / ((o - o.mean(0)) ** 2).sum()


def rmed(o, p):
    oc, pc = o - o.mean(0), p - p.mean(0)
    r = (oc * pc).sum(0) / np.maximum(np.sqrt((oc**2).sum(0) * (pc**2).sum(0)), 1e-12)
    return float(np.median(r))


def centre(a, g):
    return a - pd.DataFrame(a).groupby(g).transform("mean").to_numpy()


def load_set(st, lab, kos, feat, W8):
    smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
    e = pd.read_csv(EXT / st / "embeddings_sst_l4" / "sample_embeddings.csv")
    e = e[(e["is_best"] == 1) & e["sample_id"].isin(smp.index)].drop_duplicates("sample_id").set_index("sample_id")
    ko = pd.read_csv(EXT / "targets" / f"{st}_ko_clr_cov50.csv", index_col="sample_key")[kos]
    smp = smp.loc[smp.index.intersection(e.index).intersection(ko.index)]
    smp["embedding_row"] = e.loc[smp.index, "embedding_row"]
    frac = smp["size_fraction"].astype(str) if "size_fraction" in smp else pd.Series("nan", index=smp.index)
    grp = smp["embedding_row"].astype(str) + "|" + frac
    T = ko.loc[smp.index].groupby(grp).mean()
    meta = pd.DataFrame({"section": smp.groupby(grp)["section"].first(), "fraction": frac.groupby(grp).first(),
                         "time": pd.to_datetime(smp["time_utc"]).groupby(grp).mean()}).loc[T.index]  # fmt: skip
    meta["date"] = T.index.str.split("|").str[0]  # one water sample = one tile row (both fractions share it)
    E = sv.ext_embeddings(EXT, st)
    x = feat(E[meta["date"].astype(int).to_numpy()])
    S = W8.loc[[f"{lab}|{i}" for i in T.index]].to_numpy()
    return {"x": x, "KO": T.to_numpy(), "states": S, "meta": meta.reset_index(drop=True)}


def run_design(name, D, base, xb, Y, pen, splits, offset_groups, score_groups=None):
    """splits: list of (train idx, test idx). offset_groups: labels per local row (offset / null computed per group)."""
    rows = []
    for rep, (L, T) in enumerate(splits):
        g = offset_groups
        res = {}
        for t in ("KO", "states"):
            o, b = D[t], base[t]
            xl = D["x"][L]
            preds = {"Bio-GO-SHIP only": b[T]}

            def add_offset(p_all):
                out = p_all[T].copy()
                r = pd.DataFrame(o[L] - p_all[L]).groupby(g[L]).mean()
                for lev in np.unique(g[T]):
                    if lev in r.index:
                        out[g[T] == lev] += r.loc[lev].to_numpy()
                return out

            preds["offset"] = add_offset(b)
            for lab_, wt in (("pooled + offset", 1.0), ("pooled x10 + offset", 10.0)):
                xs = np.vstack([xb, xl])
                ys = np.vstack([Y[t], o[L]])
                w = np.r_[np.ones(len(xb)), np.full(len(L), wt)]
                p_all = wridge(xs, ys, D["x"], pen[t], w)
                preds[lab_] = add_offset(p_all)
            if len(L) >= 3:
                fitl = lambda yl: RidgeCV(alphas=ALPHAS_L, alpha_per_target=True).fit(xl, yl).predict(D["x"][T]).reshape(len(T), -1)  # noqa: E731
                preds["local ridge"] = fitl(o[L])
                preds["BGS + local ridge"] = b[T] + fitl(o[L] - b[L])
            mu = pd.DataFrame(o[L]).groupby(g[L]).mean()
            preds["local mean (null)"] = np.vstack([mu.loc[lev].to_numpy() if lev in mu.index else o[L].mean(0) for lev in g[T]])
            for m, p in preds.items():
                row = {"design": name, "rep": rep, "n_dates": len(np.unique(D["meta"]["date"].to_numpy()[L])), "n_train": len(L), "n_test": len(T), "target": t, "method": m,
                       "r2_raw": r2(o[T], p), "r_median": rmed(o[T], p)}  # fmt: skip
                if score_groups is not None:
                    sg = score_groups[T]
                    multi = pd.Series(sg).map(pd.Series(sg).value_counts()).to_numpy() >= 2
                    row["r2_within"] = r2(centre(o[T][multi], sg[multi]), centre(p[multi], sg[multi])) if multi.sum() >= 4 else np.nan
                if t == "states" and D.get("new") is not None:
                    j = D["new"]
                    row["new_state_r2"] = r2(o[T][:, [j]], p[:, [j]])
                    row["new_state_r"] = np.corrcoef(o[T][:, j], p[:, j])[0, 1] if p[:, j].std() > 0 else np.nan
                rows.append(row)
    return rows


def random_splits(n_rows, n, rng, unit=None):
    """n units (rows, or dates when unit is given) to train, the rest test."""
    u = np.arange(n_rows) if unit is None else unit
    levels = np.unique(u)
    out = []
    for _ in range(REPS):
        pick = rng.choice(levels, n, replace=False)
        L = np.where(np.isin(u, pick))[0]
        out.append((L, np.where(~np.isin(u, pick))[0]))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, ya, cr, emb = d["kos"], d["ya"], d["cr"], d["emb"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    Y = {"KO": ya, "states": W8.loc[[f"BGS|{t}" for t in d["unit"].index]][[f"c{i}" for i in range(1, 9)]].to_numpy()}
    pen = {t: mm.ridge(xb, Y[t], xb[:2], "cv", cr)[1] for t in Y}
    W8 = W8[[f"c{i}" for i in range(1, 9)]]
    rng = np.random.default_rng(0)
    rows = []
    for st, lab in SETS.items():
        D = load_set(st, lab, kos, feat, W8)
        base = {t: wridge(xb, Y[t], D["x"], pen[t]) for t in Y}
        meta = D["meta"]
        D["new"] = int(NEW_STATE[st][1:]) - 1 if st in NEW_STATE else None
        if st == "jgi_flinkstrom":
            keep = (meta["section"] == "JGI_MontereyBay").to_numpy()
            D = {**D, "x": D["x"][keep], "KO": D["KO"][keep], "states": D["states"][keep], "meta": meta[keep].reset_index(drop=True)}
            meta = D["meta"]
            base = {t: v[keep] for t, v in base.items()}
            name = "Monterey Bay"
        else:
            name = lab
        nr = len(meta)
        one = np.zeros(nr, int)
        say(f"{name}: {nr} rows; dates {meta['date'].nunique()}; sections {meta['section'].nunique()}")
        if st == "emo_bon":
            dates = meta["date"].to_numpy()
            fr = meta["fraction"].to_numpy()
            sec = meta["section"].to_numpy()
            for n in [n for n in NS if n <= meta["date"].nunique() - 5]:
                rows += run_design(f"{name}: random dates", D, base, xb, Y, pen, random_splits(nr, n, rng, dates), fr, sec)
            per_sec = meta.groupby("section")["date"].unique()
            for m in (1, 2):
                splits = []
                for _ in range(REPS):
                    pick = np.concatenate([rng.choice(v, m, replace=False) for v in per_sec if len(v) > m])
                    tr = np.isin(dates, pick)
                    has = pd.Series(tr).groupby(sec).transform("any").to_numpy()  # stations with a training date
                    splits.append((np.where(tr)[0], np.where(~tr & has)[0]))
                rows += run_design(f"{name}: {m} per station", D, base, xb, Y, pen, splits, np.char.add(sec.astype(str), fr.astype(str)), sec)
        else:
            for n in [n for n in NS if n <= nr - 5]:
                rows += run_design(f"{name}: random", D, base, xb, Y, pen, random_splits(nr, n, rng), one)
            order = np.argsort(meta["time"].to_numpy())
            if st == "jgi_flinkstrom":
                for n in [n for n in NS if n <= nr - 5]:
                    rows += run_design(f"{name}: chronological", D, base, xb, Y, pen, [(order[:n], order[n:])], one)
        # n = 0 reference on all rows
        for t in ("KO", "states"):
            row = {"design": f"{name}: n = 0", "rep": 0, "n_dates": 0, "n_train": 0, "n_test": nr, "target": t, "method": "Bio-GO-SHIP only",
                   "r2_raw": r2(D[t], base[t]), "r_median": rmed(D[t], base[t])}  # fmt: skip
            if t == "states" and D["new"] is not None:
                j = D["new"]
                row["new_state_r2"] = r2(D[t][:, [j]], base[t][:, [j]])
                row["new_state_r"] = np.corrcoef(D[t][:, j], base[t][:, j])[0, 1]
            rows.append(row)
    sc_ = pd.DataFrame(rows)
    sc_.round(4).to_csv(OUT / "scores.csv", index=False)
    cols = [c for c in ["r2_raw", "r_median", "r2_within", "new_state_r2", "new_state_r"] if c in sc_]
    key = ["design", "target", "n_dates", "method"]
    summ = sc_.groupby(key, sort=False)[cols].median().reset_index()
    summ["n_train_median"] = sc_.groupby(key, sort=False)["n_train"].median().to_numpy()
    summ["n_test_median"] = sc_.groupby(key, sort=False)["n_test"].median().to_numpy()
    summ.round(3).to_csv(OUT / "summary.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    say(summ.round(3).to_string(index=False))
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
