#!/usr/bin/env python3
"""R98 E: read yield through our pipeline per dataset: share of read pairs kept by trimming, share of reads mapped,
share of hit references passing the 50 % coverage filter, KO counts per trimmed pair and per mapped read. Bio-GO-SHIP
from the 16 R92/R96 check libraries (same pipeline as the external sets).

Output: data/results/offset_causes/library_yield.csv (per run) and library_yield_summary.csv (medians)
Usage: ~/miniforge3/bin/python3 scripts/library_yield.py
"""

from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "offset_causes"


def main():
    rows = []
    for st, lab in [("biogoship_check", "Bio-GO-SHIP (16 check libraries)"), ("tara_pacific", "Tara Pacific"), ("emo_bon", "EMO BON"),
                    ("jgi_flinkstrom", "JGI")]:  # fmt: skip
        for f in sorted((EXT / st / "mapping").glob("*/summary.tsv")):
            r = pd.read_csv(f, sep="\t").iloc[0]
            ko = EXT / st / "ko_pipeline" / "cov50" / r["run"] / "level_1_domain_ko_counts.tsv.gz"
            if not ko.exists():
                continue
            k = pd.read_csv(ko, sep="\t", usecols=["count"])["count"].sum()
            rows.append({"set": lab, "run": r["run"], "pairs_in": r["pairs_in"], "trim_keep": r["pairs_after_trim"] / r["pairs_in"],
                         "mapped_share": r["primary_mapped"] / r["primary_reads"], "cov50_refs_share": r["refs_cov50"] / max(r["refs_with_reads"], 1),
                         "ko_per_pair": k / r["pairs_after_trim"], "ko_per_mapped_read": k / r["primary_mapped"]})  # fmt: skip
    D = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    D.round(4).to_csv(OUT / "library_yield.csv", index=False)
    S = D.groupby("set")[["trim_keep", "mapped_share", "cov50_refs_share", "ko_per_pair", "ko_per_mapped_read"]].median()
    S["runs"] = D.groupby("set").size()
    S.round(4).to_csv(OUT / "library_yield_summary.csv")
    print(S.round(3).to_string())


if __name__ == "__main__":
    main()
