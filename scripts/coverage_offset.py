#!/usr/bin/env python3
"""R107 (coverage project): is the extra external error at equal distance (R106) the dataset's mean offset?

Same models, distances and tiles as scripts/coverage_error.py (R106). Added: offset-corrected errors.

Offset = mean residual (observed - predicted) of the dataset's other samples, the calibration of Figure 4c
(few_shot_external.run_design, "offset"):
  groups: Tara Pacific one group; EMO BON per size fraction (as in Fig 4c's random-dates design); Monterey Bay one
  group; JGI other sites one group (not in Fig 4c).
  Leave one date out: a row's offset is the mean residual of the group's rows from other dates (other tiles), so no
  tile calibrates itself. "in-sample" (all rows of the group, own row included) is also written as an upper bound.
Bio-GO-SHIP gets the same treatment per cruise (the held-out cruise's own offset, from its other tiles, leave one tile
out), so both sides are calibrated the same way. Distances are unchanged: the offset moves predictions, not inputs.

Error per row: states RMSE = sqrt(mean over the 8 states of (obs - pred)^2); KO = mean squared CLR error.
Outputs: data/results/coverage/tile_distance_error_offset.csv, summary_offset.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_offset.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import main_model as mm  # noqa: E402
import sst_variant as sv  # noqa: E402
from coverage_error import knn_dist, state_coef  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / ("coverage" + sv.SUFFIX)
EXT = REPO / "data" / "external"
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def loo_offset(res, group, unit):
    """Per row: mean residual of the rows in the same group but a different unit (date / tile). NaN if none."""
    out = np.full(res.shape, np.nan)
    for gv in np.unique(group):
        ig = np.flatnonzero(group == gv)
        tot, n = res[ig].sum(0), len(ig)
        for u in np.unique(unit[ig]):
            iu = ig[unit[ig] == u]
            if n - len(iu) > 0:
                out[iu] = (tot - res[iu].sum(0)) / (n - len(iu))
    return out


def insample_offset(res, group):
    return pd.DataFrame(res).groupby(group).transform("mean").to_numpy()


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, emb, cr, unit = d["kos"], d["emb"], d["cr"], d["unit"]
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb, zb = feat(emb), sc.transform(emb)
    Y = {"KO": d["ya"], "states": W8.loc[[f"BGS|{t}" for t in unit.index]].to_numpy()}
    pen = {t: mm.ridge(xb, Y[t], xb[:2], "cv", cr)[1] for t in Y}

    parts = []
    # Bio-GO-SHIP, leave one cruise out; offset = the held-out cruise's own mean residual from its other tiles
    P = {t: np.zeros_like(Y[t]) for t in Y}
    dbio, d512 = np.zeros(len(xb)), np.zeros(len(xb))
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        for t in Y:
            P[t][te] = fs.wridge(xb[tr], Y[t][tr], xb[te], pen[t])
        xm, _, B = state_coef(xb[tr], Y["states"][tr], pen["states"])
        dbio[te] = knn_dist((xb[tr] - xm) @ B, (xb[te] - xm) @ B)[0]
        d512[te] = knn_dist(zb[tr], zb[te])[0]
    parts.append(dict(set=np.full(len(xb), "Bio-GO-SHIP"), group=cr, unit=np.arange(len(xb)).astype(str), obs=Y, pred=P,
                      d_bio=dbio, d_raw512=d512))  # fmt: skip

    xm, _, B = state_coef(xb, Y["states"], pen["states"])
    bio_b = (xb - xm) @ B
    for st, lab in fs.SETS.items():
        D = fs.load_set(st, lab, kos, feat, W8)
        m = D["meta"]
        E = sv.ext_embeddings(EXT, st)[m["date"].astype(int).to_numpy()]
        name = np.array([lab if st != "jgi_flinkstrom" else ("Monterey Bay" if s == "JGI_MontereyBay" else "JGI other sites") for s in m["section"]])
        grp = np.char.add(name.astype(str), ("|" + m["fraction"].astype(str)).to_numpy()) if st == "emo_bon" else name
        parts.append(dict(set=name, group=grp, section=m["section"].astype(str).to_numpy(), fraction=m["fraction"].astype(str).to_numpy(),
                          unit=m["date"].astype(str).to_numpy(), obs={t: D[t] for t in Y},
                          pred={t: fs.wridge(xb, Y[t], D["x"], pen[t]) for t in Y},
                          d_bio=knn_dist(bio_b, (D["x"] - xm) @ B)[0], d_raw512=knn_dist(zb, sc.transform(E))[0]))  # fmt: skip

    rows = []
    for p in parts:
        r = {"set": p["set"], "group": p["group"], "d_bio": p["d_bio"], "d_raw512": p["d_raw512"]}
        for t in Y:
            res = p["obs"][t] - p["pred"][t]
            off_l, off_i = loo_offset(res, p["group"], p["unit"]), insample_offset(res, p["group"])
            f = (lambda e: np.sqrt((e**2).mean(1))) if t == "states" else (lambda e: (e**2).mean(1))
            k = "rmse_states" if t == "states" else "err_ko"
            r[k], r[f"{k}_off"], r[f"{k}_off_insample"] = f(res), f(res - off_l), f(res - off_i)
        rows.append(pd.DataFrame(r))
    R = pd.concat(rows, ignore_index=True)
    R.round(5).to_csv(OUT / "tile_distance_error_offset.csv", index=False)
    drop = R["rmse_states_off"].isna()
    say(f"Rows without an offset (no other date in their group), dropped from everything below: {int(drop.sum())} "
        + str(R[drop].groupby(["set", "group"]).size().to_dict()))
    R = R[~drop].reset_index(drop=True)

    pd.set_option("display.width", 250)
    order = ["Bio-GO-SHIP", "Tara Pacific", "JGI other sites", "EMO BON", "Monterey Bay"]
    say("Median per-row error, before and after removing the dataset's (Bio-GO-SHIP: the cruise's) mean offset.")
    say("Offset = mean residual of the group's rows from other dates (leave one date out; Bio-GO-SHIP leave one tile out).")
    M = R.groupby("set")[["rmse_states", "rmse_states_off", "rmse_states_off_insample", "err_ko", "err_ko_off", "err_ko_off_insample"]].median()
    M["n"] = R.groupby("set").size()
    say(M.reindex(order).round(4).to_string())
    for dcol, (lo, hi) in (("d_bio", (0.07, 0.15)), ("d_raw512", (9.0, 16.0))):
        say(f"\nSame-distance window {dcol} {lo}-{hi}: median error per set (n rows), raw -> offset removed")
        w = R[(R[dcol] >= lo) & (R[dcol] <= hi)]
        for s in order:
            g = w[w["set"] == s]
            if len(g):
                say(f"  {s:16s} n {len(g):4d}  states RMSE {g['rmse_states'].median():.3f} -> {g['rmse_states_off'].median():.3f}   "
                    f"KO {g['err_ko'].median():.3f} -> {g['err_ko_off'].median():.3f}")
    say("\nRatio of external error to the Bio-GO-SHIP error expected at the same distance (Bio-GO-SHIP median in its own")
    say("decile bin of that distance; tiles beyond the last bin use the last bin), median per set:")
    b = R[R["set"] == "Bio-GO-SHIP"]
    for dcol in ("d_bio", "d_raw512"):
        edges = np.quantile(b[dcol], np.linspace(0, 1, 11))
        for col in ("rmse_states", "err_ko"):
            for tag in ("", "_off"):
                ref = b.groupby(np.clip(np.digitize(b[dcol], edges[1:-1]), 0, 9))[col + tag].median()
                x = R[R["set"] != "Bio-GO-SHIP"]
                ratio = x[col + tag].to_numpy() / ref.reindex(np.clip(np.digitize(x[dcol], edges[1:-1]), 0, 9)).to_numpy()
                say(f"  {dcol:8s} {col + tag:16s}: " + ", ".join(f"{s} {np.median(ratio[x['set'].to_numpy() == s]):.2f}" for s in order[1:]))
    say("\nSpearman rho of distance vs error, after offset removal (before in brackets)")
    for dcol in ("d_bio", "d_raw512"):
        for col in ("rmse_states", "err_ko"):
            within = [spearmanr(g[dcol], g[col + "_off"])[0] for _, g in b.groupby("group") if len(g) >= 10]
            within0 = [spearmanr(g[dcol], g[col])[0] for _, g in b.groupby("group") if len(g) >= 10]
            say(f"  {dcol:8s} {col:12s}: all rows pooled {spearmanr(R[dcol], R[col + '_off'])[0]:.3f} "
                f"({spearmanr(R[dcol], R[col])[0]:.3f}); Bio-GO-SHIP within-cruise median {np.median(within):.3f} "
                f"({np.median(within0):.3f}); external within set: "
                + ", ".join(f"{s} {spearmanr(g[dcol], g[col + '_off'])[0]:.2f} ({spearmanr(g[dcol], g[col])[0]:.2f})"
                            for s, g in R[R["set"] != "Bio-GO-SHIP"].groupby("set")))  # fmt: skip
    # what the offset is made of: mean residual per state and set (observed - predicted)
    say("\nMean offset per state (observed - predicted fraction, all rows of the set; Bio-GO-SHIP: mean over cruises of the")
    say("cruise mean; |.| shown as the mean absolute cruise offset). c6, c7, c8 are the coastal states the external sets add to the joint fit (Fig 4a)")
    names = W8.columns
    tab = {}
    for p in parts:
        res = p["obs"]["states"] - p["pred"]["states"]
        g = pd.DataFrame(res, columns=names).groupby(p["set"]).mean() if p["set"][0] != "Bio-GO-SHIP" else None
        if g is None:
            cm = pd.DataFrame(res, columns=names).groupby(p["group"]).mean()
            tab["Bio-GO-SHIP |cruise|"] = cm.abs().mean()
        else:
            for s_, r_ in g.iterrows():
                tab[s_] = r_
    T = pd.DataFrame(tab).T.reindex(["Bio-GO-SHIP |cruise|", *order[1:]])
    T["sum|.|"] = T.abs().sum(1)
    say(T.round(3).to_string())

    # EMO BON: offset per station x fraction (Fig 4c "1 / 2 per station" designs) instead of per fraction
    e = [p for p in parts if p["set"][0] == "EMO BON"][0]
    res = e["obs"]["states"] - e["pred"]["states"]
    for lab_, grp in (("per fraction (as above)", e["group"]), ("per station x fraction", (pd.Series(e["section"]) + "|" + pd.Series(e["fraction"])).to_numpy())):
        off = loo_offset(res, grp, e["unit"])
        ok = ~np.isnan(off).any(1)
        rm = np.sqrt(((res - off) ** 2).mean(1))
        say(f"EMO BON offset {lab_}: rows with an offset {ok.sum()} of {len(ok)}; median states RMSE {np.median(rm[ok]):.4f} "
            f"(same rows, no offset {np.median(np.sqrt((res[ok] ** 2).mean(1))):.4f}; per-fraction offset "
            f"{np.median(np.sqrt(((res - loo_offset(res, e['group'], e['unit'])) ** 2).mean(1))[ok]):.4f})")
    (OUT / "summary_offset.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
