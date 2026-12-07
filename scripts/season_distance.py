#!/usr/bin/env python3
"""Coverage project R118: how far does one season move a point in Granite space, in kilometres of same-day travel?

Replaces the season x latitude table of R116 (user, 2026-12-07). Same Granite space as scripts/coverage_distance.py
(StandardScaler + PCA on the X10 tiles, 32 PCs, Euclidean distance).
Curve: pairs of X10 tiles imaged on the same UTC day, binned by great-circle separation of the tile centres
(< 50, 50-100, 100-250, 250-500, 500-1,000, >= 1,000 km): median Granite distance per bin.
Bands: same point, different season (one pair per point and season pair, first try of each season), and as the
overpass floor same point, same season, different day (a second or third try that was also clear).
Crossing: where the season band meets the curve (linear in log km between bin medians) = "one season moves the water
as far as travelling ~X km on one day". 95% intervals: bootstrap over anchors (pairs within an anchor are not
independent), 500 draws. Split by latitude (|lat| of the point; same-day pairs need both tiles in the band).
Outputs: data/results/coverage_reference/season_distance_x10_ostia/{curve.csv, bands.csv, crossing.csv, summary.txt}
Usage: BGS_SST=ostia OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/season_distance.py
"""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts"), str(REPO / "figures")]
import granite_cluster_check as gc  # noqa: E402
import sst_variant as sv  # noqa: E402

OUT = REPO / "data" / "results" / "coverage_reference" / ("season_distance_x10" + sv.SUFFIX)
N_PC, N_BOOT = 32, 500
EDGES = [0, 50, 100, 250, 500, 1000, 20000]
LABELS = ["<50", "50-100", "100-250", "250-500", "500-1k", "≥1k"]
LAT = {"all": (0, 90), "0-23.5": (0, 23.5), "23.5-40": (23.5, 40), "40-70": (40, 70)}
say = gc.say


def hav(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2))
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(a))


def pairs(R, X):
    """All tile pairs of interest: kind, separation km, Granite distance, anchors and |lat| of both."""
    R = R.assign(day=pd.to_datetime(R["tile_date"], utc=True).dt.strftime("%Y-%m-%d"), alat=R["lat"].abs())
    rows = []
    for _, g in R.groupby("day"):
        if len(g) < 2:
            continue
        i, j = np.array(list(combinations(g.index, 2))).T
        rows.append(pd.DataFrame({"kind": "same day", "i": i, "j": j}))
    for _, g in R.groupby("point_id"):
        first = g.sort_values("try").drop_duplicates("season")
        if len(first) >= 2:
            i, j = np.array(list(combinations(first.index, 2))).T
            rows.append(pd.DataFrame({"kind": "same point, other season", "i": i, "j": j}))
        for _, s in g.groupby("season"):
            if s["day"].nunique() >= 2:
                i, j = np.array(list(combinations(s.index, 2))).T
                keep = s.loc[i, "day"].to_numpy() != s.loc[j, "day"].to_numpy()
                rows.append(pd.DataFrame({"kind": "same point, same season, other day", "i": i[keep], "j": j[keep]}))
    Q = pd.concat(rows, ignore_index=True)
    i, j = Q["i"].to_numpy(), Q["j"].to_numpy()
    Q["km"] = hav(R["tile_lat"].to_numpy()[i], R["tile_lon"].to_numpy()[i], R["tile_lat"].to_numpy()[j], R["tile_lon"].to_numpy()[j])
    Q["g"] = np.linalg.norm(X[i] - X[j], axis=1)
    Q["anchor_i"], Q["anchor_j"] = R["anchor"].to_numpy()[i], R["anchor"].to_numpy()[j]
    Q["alat_i"], Q["alat_j"] = R["alat"].to_numpy()[i], R["alat"].to_numpy()[j]
    Q["stratum"] = np.where(R["stratum"].to_numpy()[i] == R["stratum"].to_numpy()[j], R["stratum"].to_numpy()[i], "mixed")
    Q["bin"] = pd.cut(Q["km"], EDGES, labels=LABELS, right=False)
    return Q


def stats(Q, anchors):
    """Curve (median g and km per bin) and band medians for one set of pairs."""
    d = Q[Q["kind"] == "same day"]
    c = d.groupby("bin", observed=False).agg(km=("km", "median"), g=("g", "median"), n=("g", "size"))
    b = Q[Q["kind"] != "same day"].groupby("kind")["g"].agg(["median", "size"])
    return c, b


def crossing(c, level):
    """km where the median curve first reaches level (log-linear between bin medians); nan if outside."""
    c = c.dropna()
    km, g = np.log10(c["km"].to_numpy()), c["g"].to_numpy()
    if level <= g[0]:
        return float("nan") if level < g[0] else 10 ** km[0]
    for k in range(1, len(g)):
        if g[k] >= level:
            return 10 ** (km[k - 1] + (level - g[k - 1]) / (g[k] - g[k - 1]) * (km[k] - km[k - 1]))
    return float("inf")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    R, ER, _ = gc.load_x10()
    sc = StandardScaler().fit(ER)
    X = PCA(n_components=64, random_state=0).fit(sc.transform(ER)).transform(sc.transform(ER))[:, :N_PC]
    Q = pairs(R, X)
    say(f"Pairs: {Q['kind'].value_counts().to_dict()}")
    rng = np.random.default_rng(0)
    anchors = R["anchor"].unique()
    curves, bands, cross = [], [], []
    for lab, (lo, hi) in LAT.items():
        q = Q[(Q["alat_i"] >= lo) & (Q["alat_i"] < hi) & (Q["alat_j"] >= lo) & (Q["alat_j"] < hi)]
        c, b = stats(q, anchors)
        boot_c, boot_b, boot_x = [], [], []
        by_i = {a: ix for a, ix in q.groupby("anchor_i").groups.items()}
        an = np.array(list(by_i))
        for _ in range(N_BOOT):  # resample anchors (by the first tile's anchor); a pair counts once per draw of it
            ix = np.concatenate([by_i[a] for a in rng.choice(an, len(an))])
            cb, bb = stats(q.loc[ix], anchors)
            boot_c.append(cb["g"].to_numpy())
            boot_b.append(bb["median"].reindex(b.index).to_numpy())
            boot_x.append([crossing(cb, v) for v in bb["median"].reindex(b.index)])
        boot_c, boot_b, boot_x = np.array(boot_c), np.array(boot_b), np.array(boot_x, dtype=float)
        c["lo"], c["hi"] = np.nanpercentile(boot_c, 2.5, 0), np.nanpercentile(boot_c, 97.5, 0)
        b["lo"], b["hi"] = np.nanpercentile(boot_b, 2.5, 0), np.nanpercentile(boot_b, 97.5, 0)
        curves.append(c.reset_index().assign(lat=lab))
        bands.append(b.reset_index().assign(lat=lab))
        for k, kind in enumerate(b.index):
            x = crossing(c, b.loc[kind, "median"])
            xs = boot_x[:, k]
            cross.append({"lat": lab, "kind": kind, "km": x, "lo": np.nanpercentile(xs, 2.5), "hi": np.nanpercentile(xs, 97.5),
                          "share_beyond_last_bin": np.mean(np.isinf(xs))})  # fmt: skip
    C, B, X_ = pd.concat(curves), pd.concat(bands), pd.DataFrame(cross)
    C.round(4).to_csv(OUT / "curve.csv", index=False)
    B.round(4).to_csv(OUT / "bands.csv", index=False)
    X_.round(1).to_csv(OUT / "crossing.csv", index=False)
    pd.set_option("display.width", 250)
    say("\nSame-day curve: median Granite distance by separation (95% CI, bootstrap over anchors)")
    say(C.pivot_table(index="lat", columns="bin", values="g", observed=False)[LABELS].round(2).to_string())
    say(C.pivot_table(index="lat", columns="bin", values="n", observed=False)[LABELS].to_string())
    say("\nBands (median Granite distance, 95% CI, pairs)")
    say(B.round(3).to_string(index=False))
    say("\nCrossing: km of same-day separation with the same median Granite distance (95% CI)")
    say(X_.round(1).to_string(index=False))
    for st in ["coastal", "open"]:
        q = Q[Q["stratum"] == st]
        c, b = stats(q, anchors)
        say(f"\n{st} only: curve {c['g'].round(2).tolist()}; bands {b['median'].round(2).to_dict()}; crossing "
            f"{ {k: round(crossing(c, v), 1) for k, v in b['median'].items()} }")
    (OUT / "summary.txt").write_text("\n".join(gc.LOG) + "\n")
    say(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
