#!/usr/bin/env python3
"""R105: R94 extended. (1) Does KO R2 keep rising or plateau beyond n = 30 local samples? Random designs up to the
set size - 5 (Tara to 74, Monterey Bay to 33, EMO BON to 27 dates). (2) Per-state skill per dataset after n local
samples (for Figure 4d), with Bio-GO-SHIP's own leave-cruise-out skill as the fourth dataset.

Same training, methods and scores as scripts/few_shot_external.py (imported). Per-state scores (states target):
R2 against the mean of the test rows and Pearson r, per state, per repeat; medians over 50 repeats. Bio-GO-SHIP:
leave-one-cruise-out ridge (the same per-column penalty), per state R2 against the overall mean of the pooled
held-out predictions, and the same R2 within cruises (each cruise's mean removed from observed and predicted).
Plateau reference: local-only leave-one-out ridge (R94 check) and BGS + local ridge leave-one-out on the whole set.

Outputs: data/results/few_shot/{extended_summary.csv, state_scores.csv, extended.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/few_shot_extended.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "few_shot"
ORDER = ["c4", "c5", "c1", "c3", "c2", "c7", "c6", "c8"]
NS = {"Tara Pacific": [1, 2, 3, 5, 10, 20, 30, 40, 50, 60, 74], "Monterey Bay": [1, 2, 3, 5, 10, 20, 25, 30, 33],
      "EMO BON": [1, 2, 3, 5, 10, 20, 25, 27]}  # fmt: skip
STATE_METHODS = ["Bio-GO-SHIP only", "offset", "pooled x10 + offset", "BGS + local ridge", "local mean (null)"]
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def r2col(o, p):
    return 1 - ((o - p) ** 2).sum(0) / ((o - o.mean(0)) ** 2).sum(0)


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, ya, cr, emb = d["kos"], d["ya"], d["cr"], d["emb"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    Y = {"KO": ya, "states": W8.loc[[f"BGS|{t}" for t in d["unit"].index]].to_numpy()}
    pen = {t: mm.ridge(xb, Y[t], xb[:2], "cv", cr)[1] for t in Y}
    cols = [int(c[1:]) - 1 for c in ORDER]

    # Bio-GO-SHIP: leave one cruise out, per state
    Ys = Y["states"]
    P = np.zeros_like(Ys)
    for c in np.unique(cr):
        te = cr == c
        P[te] = fs.wridge(xb[~te], Ys[~te], xb[te], pen["states"])
    cen = lambda a: a - pd.DataFrame(a).groupby(cr).transform("mean").to_numpy()  # noqa: E731
    st_rows = []
    for j, c in zip(cols, ORDER):
        st_rows.append({"dataset": "Bio-GO-SHIP", "n_dates": 0, "method": "leave-cruise-out", "state": c,
                        "mean_fraction": Ys[:, j].mean(), "r2": r2col(Ys[:, [j]], P[:, [j]])[0],
                        "r": np.corrcoef(Ys[:, j], P[:, j])[0, 1], "r2_within_cruise": r2col(cen(Ys[:, [j]]), cen(P[:, [j]]))[0]})  # fmt: skip
    say(f"Bio-GO-SHIP leave-cruise-out state R2 (pooled over the 8 states): {fs.r2(Ys, P):.3f}; "
        f"within cruises: {fs.r2(cen(Ys), cen(P)):.3f}")
    ko_lco = np.zeros_like(Y["KO"])
    for c in np.unique(cr):
        te = cr == c
        ko_lco[te] = fs.wridge(xb[~te], Y["KO"][~te], xb[te], pen["KO"])
    say(f"Bio-GO-SHIP leave-cruise-out KO R2 (pooled over KOs, against the overall mean): {fs.r2(Y['KO'], ko_lco):.3f}; "
        f"within cruises: {fs.r2(cen(Y['KO']), cen(ko_lco)):.3f}")

    rng = np.random.default_rng(1)
    rows = []
    for st, lab in fs.SETS.items():
        D = fs.load_set(st, lab, kos, feat, W8)
        base = {t: fs.wridge(xb, Y[t], D["x"], pen[t]) for t in Y}
        meta = D["meta"]
        D["new"] = None
        if st == "jgi_flinkstrom":
            keep = (meta["section"] == "JGI_MontereyBay").to_numpy()
            D = {**D, "x": D["x"][keep], "KO": D["KO"][keep], "states": D["states"][keep], "meta": meta[keep].reset_index(drop=True)}
            base = {t: v[keep] for t, v in base.items()}
            name = "Monterey Bay"
        else:
            name = lab
        meta = D["meta"]
        nr = len(meta)
        unit = meta["date"].to_numpy() if st == "emo_bon" else None
        grp = meta["fraction"].to_numpy() if st == "emo_bon" else np.zeros(nr, int)
        nu = meta["date"].nunique() if st == "emo_bon" else nr
        say(f"{name}: {nr} rows, {nu} units")
        for n in [n for n in NS[name] if n <= nu - 5]:
            splits = fs.random_splits(nr, n, rng, unit)
            rows += [{**r, "design": name} for r in fs.run_design(name, D, base, xb, Y, pen, splits, grp)]
            # per-state scores for the states target
            for rep, (L, T) in enumerate(splits):
                o, b = D["states"], base["states"]
                preds = {"Bio-GO-SHIP only": b[T]}
                rr = pd.DataFrame(o[L] - b[L]).groupby(grp[L]).mean()
                off = b[T].copy()
                for lev in np.unique(grp[T]):
                    if lev in rr.index:
                        off[grp[T] == lev] += rr.loc[lev].to_numpy()
                preds["offset"] = off
                w = np.r_[np.ones(len(xb)), np.full(len(L), 10.0)]
                pa = fs.wridge(np.vstack([xb, D["x"][L]]), np.vstack([Y["states"], o[L]]), D["x"], pen["states"], w)
                rr = pd.DataFrame(o[L] - pa[L]).groupby(grp[L]).mean()
                pp = pa[T].copy()
                for lev in np.unique(grp[T]):
                    if lev in rr.index:
                        pp[grp[T] == lev] += rr.loc[lev].to_numpy()
                preds["pooled x10 + offset"] = pp
                if len(L) >= 3:
                    from sklearn.linear_model import RidgeCV

                    preds["BGS + local ridge"] = b[T] + RidgeCV(alphas=fs.ALPHAS_L, alpha_per_target=True).fit(D["x"][L], o[L] - b[L]).predict(D["x"][T])
                mu = pd.DataFrame(o[L]).groupby(grp[L]).mean()
                preds["local mean (null)"] = np.vstack([mu.loc[lev].to_numpy() if lev in mu.index else o[L].mean(0) for lev in grp[T]])
                for m, p in preds.items():
                    rc = r2col(o[T], p)
                    for j, c in zip(cols, ORDER):
                        rr_ = np.corrcoef(o[T][:, j], p[:, j])[0, 1] if p[:, j].std() > 0 and o[T][:, j].std() > 0 else np.nan
                        st_rows.append({"dataset": name, "n_dates": n, "rep": rep, "method": m, "state": c,
                                        "mean_fraction": o[:, j].mean(), "r2": rc[j], "r": rr_})  # fmt: skip
        # plateau references: leave-one-out on the whole set
        from sklearn.linear_model import RidgeCV

        for t in ("KO", "states"):
            o, b = D[t], base[t]
            u = unit if unit is not None else np.arange(nr)
            pl, pbl = np.zeros_like(o), np.zeros_like(o)
            for lev in np.unique(u):
                te = u == lev
                m1 = RidgeCV(alphas=fs.ALPHAS_L, alpha_per_target=True).fit(D["x"][~te], o[~te])
                pl[te] = m1.predict(D["x"][te])
                m2 = RidgeCV(alphas=fs.ALPHAS_L, alpha_per_target=True).fit(D["x"][~te], o[~te] - b[~te])
                pbl[te] = b[te] + m2.predict(D["x"][te])
            rows += [{"design": name, "n_dates": nu - 1, "target": t, "method": "leave-one-out local ridge", "r2_raw": fs.r2(o, pl), "r_median": fs.rmed(o, pl)},
                     {"design": name, "n_dates": nu - 1, "target": t, "method": "leave-one-out BGS + local ridge", "r2_raw": fs.r2(o, pbl), "r_median": fs.rmed(o, pbl)}]  # fmt: skip

    sc_ = pd.DataFrame(rows)
    summ = sc_.groupby(["design", "target", "n_dates", "method"], sort=False)[["r2_raw", "r_median"]].median().reset_index()
    summ.round(4).to_csv(OUT / "extended_summary.csv", index=False)
    S = pd.DataFrame(st_rows)
    SS = S.groupby(["dataset", "n_dates", "method", "state"], sort=False)[["mean_fraction", "r2", "r", "r2_within_cruise"]].median().reset_index()
    SS.round(4).to_csv(OUT / "state_scores.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    for t in ("KO", "states"):
        say(f"\n{t}: r2_raw (median over 50 repeats; leave-one-out rows at n = set size - 1)")
        say(summ[summ["target"] == t].pivot_table(index=["design", "n_dates"], columns="method", values="r2_raw", sort=False).round(3).to_string())
    for name in NS:
        for n in (20, max(n for n in NS[name] if n in SS[SS["dataset"] == name]["n_dates"].unique())):
            x = SS[(SS["dataset"] == name) & (SS["n_dates"] == n)]
            say(f"\n{name}, n = {n}: per-state R2 (rows) by method; mean fraction")
            say(x.pivot_table(index="state", columns="method", values="r2", sort=False).reindex(ORDER).join(
                x.groupby("state")["mean_fraction"].first()).round(3).to_string())  # fmt: skip
    say("\nBio-GO-SHIP leave-cruise-out per state:")
    say(SS[SS["dataset"] == "Bio-GO-SHIP"].set_index("state")[["mean_fraction", "r2", "r", "r2_within_cruise"]].round(3).to_string())
    (OUT / "extended.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
