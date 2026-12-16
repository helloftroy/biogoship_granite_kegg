#!/usr/bin/env python3
"""Taxonomic breadth of every KO (RESULTS.md R101 addendum part 7): how many genera carry its reads.

Per KO, genus-level KO reads (level_6_genus files of data/targets/taxa/ko_by_taxon, the libraries of ko_carrier.py)
pooled over all kept libraries; unassigned genus reads left out. Reported:
  n_genera_eff    effective number of genera, exp(Shannon) of the genus shares
  n_genera_90     smallest number of genera holding 90% of the assigned reads
  top_genus, top_share  the genus with most reads and its share of the assigned reads
  assigned_share  share of the KO's genus-level reads with a genus
Core (3,933) and patchy KOs alike.

Output: data/results/ko_carrier/ko_breadth.csv
Usage:  ~/miniforge3/bin/python3 scripts/ko_breadth.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import ko_carrier as kc  # noqa: E402


def main():
    info = kc.libraries()
    best = pd.read_csv(REPO / "data" / "results" / "main_model" / "fig1_gene_best.csv", index_col="ko")
    kset = set(best.index)
    parts, missing = [], 0
    for i, lib in enumerate(info.index):
        f = kc.STASH / lib / "level_6_genus_ko_counts.tsv.gz"
        if not f.exists():
            missing += 1
            continue
        t = pd.read_csv(f, sep="\t", usecols=["taxon", "ko", "count"])
        t["ko"] = t["ko"].str.replace("ko:", "", regex=False)
        t = t[t["ko"].isin(kset)]
        t["g"] = kc.taxkey(t["taxon"], 6)
        parts.append(t.groupby(["ko", "g"])["count"].sum())
        if len(parts) >= 100:
            parts = [pd.concat(parts).groupby(level=[0, 1]).sum()]
        if i % 300 == 0:
            print(f"  {i:,} / {len(info):,}", flush=True)
    pooled = pd.concat(parts).groupby(level=[0, 1]).sum()
    print(f"libraries {len(info):,}, without genus file {missing}")
    tot = pooled.groupby(level=0).sum()
    a = pooled.drop("unassigned", level=1, errors="ignore")
    a = a[a > 0]
    sh = a / a.groupby(level=0).transform("sum")
    H = -(sh * np.log(sh)).groupby(level=0).sum()

    def n90(s):
        v = np.sort(s.to_numpy())[::-1]
        return int(np.searchsorted(np.cumsum(v), 0.9) + 1)

    out = pd.DataFrame({
        "n_genera_eff": np.exp(H),
        "n_genera_90": sh.groupby(level=0).apply(n90),
        "top_genus": a.groupby(level=0).idxmax().map(lambda x: x[1].split(";", 1)[1]),
        "top_share": sh.groupby(level=0).max(),
        "assigned_share": a.groupby(level=0).sum() / tot,
        "n_genera": sh.groupby(level=0).size(),
    })
    out.rename_axis("ko").round(4).to_csv(REPO / "data" / "results" / "ko_carrier" / "ko_breadth.csv")
    print(out.describe().round(2).to_string())


if __name__ == "__main__":
    main()
