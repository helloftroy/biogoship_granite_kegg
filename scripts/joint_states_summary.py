#!/usr/bin/env python3
"""R95: the joint k = 8 states (R93) per dataset: how much of each dataset they capture, how large each state is in it,
and (reference for the transfer question) Granite skill on the eight fractions.

1. Captured share. Rows are square-root genus shares (Hellinger), so every row has ||x||^2 = 1 and the reconstruction
   residual ||x - WH||^2 is a share of the row's total. Per dataset:
     captured        1 - mean residual
     R2 vs set mean  1 - sum residual / sum ||x - mean_set||^2  (how much of the dataset's own variation the states
                     reproduce; the stricter number)
   Also for the Bio-GO-SHIP-only five states (same genus space) as the baseline.
2. Proportions: mean state fraction per dataset (fractions per row sum to 1). Monterey Bay is shown separately from the
   other JGI sites (North Sea, South Atlantic, Marineland).
3. Granite -> eight fractions, no local samples: Bio-GO-SHIP held-out cruise (leave-cruise-out, ridge "cv", as the main
   model) and Tara / EMO BON / Monterey Bay (trained on all Bio-GO-SHIP tiles, as R90). Per state R2 (against the set's
   own mean, raw) and r; pooled R2 over the eight columns.

Outputs: data/results/joint_nmf/{dataset_summary.csv, state_skill.csv, map_points.csv, r95_summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/joint_states_summary.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import joint_nmf as jn  # noqa: E402

OUT = REPO / "data" / "results" / "joint_nmf"
EXT = REPO / "data" / "external"
# joint k = 8 component -> name (R93), ordered: the five Bio-GO-SHIP states warm -> cold, then the new ones
STATES = [("c4", "Tropical surface"), ("c5", "Prochlorococcus"), ("c1", "Oligotrophic gyre"), ("c3", "?"), ("c2", "Cold productive"),
          ("c7", "Coastal Synechococcus / Ostreococcus"), ("c6", "European coastal"), ("c8", "Upwelling Roseobacter")]  # fmt: skip
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def dataset_label(st, sec):
    if st == "JGI":
        return "Monterey Bay" if sec == "JGI_MontereyBay" else "JGI other sites"
    return st


def main():
    b = jn.build_rows()
    sh, dset = b["shares"], b["set"]
    names = ["Bio-GO-SHIP", "EMO BON", "JGI", "Tara Pacific"]
    keep = np.zeros(sh.shape[1], bool)
    for nm in names:
        keep |= ((sh[dset == nm] >= 1e-3).mean(0) >= 0.25).to_numpy()
    cols = sh.columns[keep]
    G = sh[cols].copy()
    G["other"] = sh.drop(columns=cols).sum(1)
    X = np.sqrt(G.to_numpy())
    m, W = jn.fit(X, 8)
    F, _ = jn.fractions(W, m.components_)
    ref = pd.read_csv(OUT / "weights_k8.csv", index_col=0)
    assert np.abs(F - ref.loc[G.index, [f"c{i}" for i in range(1, 9)]].to_numpy()).max() < 1e-3, "k = 8 refit differs from R93"
    res8 = ((X - W @ m.components_) ** 2).sum(1)
    isb = (dset == "Bio-GO-SHIP").to_numpy()
    m5, _ = jn.fit(X[isb], 5)
    res5 = ((X - m5.transform(X) @ m5.components_) ** 2).sum(1)
    lab = np.array([dataset_label(s, c) for s, c in zip(dset, b["section"])])
    order = ["Bio-GO-SHIP", "Tara Pacific", "EMO BON", "Monterey Bay", "JGI other sites"]
    rows = []
    for nm in order:
        k = lab == nm
        ss = ((X[k] - X[k].mean(0)) ** 2).sum()
        row = {"dataset": nm, "rows": int(k.sum()), "captured_k8": 1 - res8[k].mean(), "captured_bgs5": 1 - res5[k].mean(),
               "residual_median_k8": np.median(res8[k]), "r2_vs_set_mean_k8": 1 - res8[k].sum() / ss,
               "r2_vs_set_mean_bgs5": 1 - res5[k].sum() / ss,
               **{f"frac_{c}": F[k, int(c[1:]) - 1].mean() for c, _ in STATES}}  # fmt: skip
        rows.append(row)
    ds = pd.DataFrame(rows)
    ds.round(4).to_csv(OUT / "dataset_summary.csv", index=False)
    say("1-2. captured share (1 - mean Hellinger residual), R2 vs the set's own mean, mean state fractions:")
    say(ds.round(3).to_string(index=False))

    # 3. Granite -> eight fractions, no local samples
    import main_model as mm
    import few_shot_external as fs
    from water_mass_test import features

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    emb, cr = d["emb"], d["cr"]
    W8 = ref[[f"c{i}" for i in range(1, 9)]]
    Yb = W8.loc[[f"BGS|{t}" for t in d["unit"].index]].to_numpy()
    pred, _ = mm.loco(d, Yb, [("granite", "cv")])
    pb = pred[("granite", "cv")]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    pen = mm.ridge(xb, Yb, xb[:2], "cv", cr)[1]
    sk = []

    def score(name, o, p):
        for c, nm in STATES:
            j = int(c[1:]) - 1
            sd = o[:, j].std()
            sk.append({"dataset": name, "state": c, "name": nm, "mean_obs": o[:, j].mean(), "mean_pred": p[:, j].mean(), "sd_obs": sd,
                       "sd_pred": p[:, j].std(), "r2": 1 - ((o[:, j] - p[:, j]) ** 2).mean() / sd**2 if sd > 0 else np.nan,
                       "r2_centred": 1 - (((o[:, j] - o[:, j].mean()) - (p[:, j] - p[:, j].mean())) ** 2).mean() / sd**2 if sd > 0 else np.nan,
                       "r": np.corrcoef(o[:, j], p[:, j])[0, 1] if p[:, j].std() > 0 and sd > 0 else np.nan})  # fmt: skip
        sk.append({"dataset": name, "state": "all", "name": "pooled", "r2": fs.r2(o, p),
                   "r2_centred": fs.r2(o - o.mean(0), p - p.mean(0)), "r": fs.rmed(o, p)})  # fmt: skip

    score("Bio-GO-SHIP (held-out cruise)", Yb, pb)
    for st, lb in [("tara_pacific", "Tara Pacific"), ("emo_bon", "EMO BON"), ("jgi_flinkstrom", "JGI")]:
        D = fs.load_set(st, lb, d["kos"], feat, W8)
        p = fs.wridge(xb, Yb, D["x"], pen)
        k = np.ones(len(p), bool) if st != "jgi_flinkstrom" else (D["meta"]["section"] == "JGI_MontereyBay").to_numpy()
        score("Monterey Bay" if st == "jgi_flinkstrom" else lb, D["states"][k], p[k])
    skd = pd.DataFrame(sk)
    skd.round(4).to_csv(OUT / "state_skill.csv", index=False)
    say("\n3. Granite -> eight fractions, no local samples (r2 raw against the set's mean; r2_centred after removing each "
        "state's set-wide offset):")
    say(skd.round(3).to_string(index=False))

    # map points
    pts = [pd.DataFrame({"dataset": "Bio-GO-SHIP", "lat": d["unit"]["sample_lat"].to_numpy(), "lon": d["unit"]["sample_lon"].to_numpy()})]
    for st, lb in [("tara_pacific", "Tara Pacific"), ("emo_bon", "EMO BON"), ("jgi_flinkstrom", "JGI")]:
        s = pd.read_csv(EXT / "targets" / f"{st}_samples.csv")
        s["dataset"] = [dataset_label(lb, c) for c in s["section"]]
        pts.append(s[["dataset", "lat", "lon"]].drop_duplicates())
    pd.concat(pts).round(4).to_csv(OUT / "map_points.csv", index=False)
    (OUT / "r95_summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
