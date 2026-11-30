#!/usr/bin/env python3
"""R77: R22 (taxa as targets) rerun under the main-model setup of R59/R71.

Differences from R22: the samples and tiles of the KO main model (ko_samples.csv: depth <= 10 m, >= 1e5 KO reads,
no controls), samples sharing a Granite tile averaged into one row; technical part removed in-sample per taxon (platform
group + 8-knot spline of log10 read pairs, R70/R71); ridge penalty per taxon by leave-cruise-out inside the training
cruises ("cv"); 13 cruises held out. Within-tile ceiling per taxon as module_predictability.py (replicate samples in
a tile).

Targets: the coverage_50 taxon read-count CLRs of R21 (data/targets/taxa/taxa_<rank>_clr.csv; taxa in >= 90% of
samples), ranks domain, phylum, class, order, family, genus.
Models (scripts/main_model.py): granite (32 PCs), temp (in-situ temperature spline), baseline (PCs + temperature),
sat_mld (OLCI + SST + mixed layer).

Outputs (data/results/taxa_main_model/): scores.csv (pooled explained per rank and model), taxon_r2.csv (per taxon
pooled R2 per model, ceiling, R2 / ceiling), summary.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/taxa_main_model.py [--ranks domain phylum ...]
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "taxa_main_model"
TX = REPO / "data" / "targets" / "taxa"
RANKS = ["domain", "phylum", "class", "order", "family", "genus"]
MODELS = [("granite", "cv"), ("temp", "cv"), ("baseline", "cv"), ("sat_mld", "cv")]
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def ceiling(d, path):
    st = pd.read_csv(path, index_col="sample_key")[d["kos"]]
    members = d["rows"].groupby("tile_key")["sample_id"].agg(list).reindex(d["unit"].index)
    diffs = []
    for samples in members[members.str.len() >= 2]:
        v = st.reindex([x for x in samples if x in st.index]).to_numpy()
        diffs += [v[i] - v[j] for i in range(len(v)) for j in range(i + 1, len(v))]
    sigma2 = (np.array(diffs) ** 2).mean(0) / 2
    within = sigma2 * (1 / d["k"]).sum()
    ss = ((d["ya"] - d["ya"].mean(0)) ** 2).sum(0)
    return within, ss, 1 - within / ss


def run_rank(rank, fs, ks):
    src = pd.read_csv(TX / f"taxa_{rank}_clr.csv", index_col="sample_key")
    src = src[src.index.isin(ks.index)]
    path = OUT / "targets" / f"taxa_{rank}_clr.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    src.to_csv(path)
    mm.TARGETS[f"tax_{rank}"] = path
    t0 = time.time()
    d = mm.setup(f"tax_{rank}", fs, ks)
    pred, _ = mm.loco(d, d["ya"], MODELS)
    y = d["ya"]
    ss = ((y - y.mean(0)) ** 2).sum(0)
    within, _, ceil = ceiling(d, path)
    tab = pd.DataFrame({"rank": rank, "taxon": d["kos"], "ceiling": ceil, "tech_share": (d["tech"] ** 2).sum(0) /
                        ((d["y"] - d["y"].mean(0)) ** 2).sum(0)})  # fmt: skip
    rows = []
    for (m, p), v in pred.items():
        tab[f"r2_{m}"] = 1 - ((y - v) ** 2).sum(0) / ss
        rows.append({"rank": rank, "model": m, "taxa": y.shape[1], "tiles": len(y), "explained": mm.explained(y, v),
                     "median_r2": float(np.median(tab[f"r2_{m}"]))})  # fmt: skip
    tab["frac_granite"] = tab["r2_granite"] / tab["ceiling"].clip(lower=0.1)
    say(f"{rank}: {y.shape[1]} taxa, {len(y)} tiles, {d['rows']['sample_id'].nunique()} samples, {time.time() - t0:.0f} s; "
        f"median ceiling {np.median(ceil):.3f}; technical share median {tab['tech_share'].median():.3f}")  # fmt: skip
    for r in rows:
        say(f"   {r['model']:9s} pooled explained {r['explained']:7.2%}  median taxon R2 {r['median_r2']:.3f}")
    return tab, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranks", nargs="+", default=RANKS, choices=RANKS)
    a = ap.parse_args()
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    OUT.mkdir(parents=True, exist_ok=True)
    tabs, rows = [], []
    for r in a.ranks:
        t, s = run_rank(r, fs, ks)
        tabs.append(t)
        rows += s
    for name, new, key in [("taxon_r2.csv", pd.concat(tabs), ["rank", "taxon"]), ("scores.csv", pd.DataFrame(rows), ["rank", "model"])]:
        p = OUT / name
        if p.exists():
            old = pd.read_csv(p)
            new = pd.concat([old[~old["rank"].isin(a.ranks)], new])
        new["_o"] = new["rank"].map({k: i for i, k in enumerate(RANKS)})
        new.sort_values("_o", kind="stable").drop(columns="_o").round(5).to_csv(p, index=False)
    with open(OUT / "summary.txt", "a") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
