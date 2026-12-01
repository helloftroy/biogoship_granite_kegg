#!/usr/bin/env python3
"""R99 plan: make external reads look like Bio-GO-SHIP reads before mapping, to test how much of the offset (R98)
harmonization removes. Three variants of each selected run, made on Morrill by cluster/harmonize_reads.sbatch from the
already downloaded first-20 M-pair fastqs, then mapped and counted with the unchanged pipeline:

  D   depth-matched: the first n_d pairs, n_d = pairs expected to give the Bio-GO-SHIP tile median of KO counts
      (3.42 M, R98) at this run's own yield (KO counts per trimmed pair, R98 library_yield.csv) / trim survival
  P   pair-matched: the first n_p = 9.67 M pairs (Bio-GO-SHIP tile median 14.08 M read pairs x 0.687 kept by trimming),
      reads untouched
  DL  pair- and length-matched: as P, each pair truncated to a (length 1, length 2) drawn from the Bio-GO-SHIP
      post-trimming length distribution (16 check libraries, cluster/harmonize_reads.sbatch --lengths)
Comparisons: original (20 M) vs P = read depth; P vs DL = read length at equal pairs; DL = full Bio-GO-SHIP mimic
(should land near 3.4 M KO counts if length explains the yield gap); D = the cheap KO-count match.

Runs: Tara Pacific 30, EMO BON 0.2-3 um 30, JGI Monterey Bay 20 (kept samples, mapped, spread over samples by a seeded
draw). EMO BON 3-200 um is left out (already below Bio-GO-SHIP KO counts).
Output: data/external/harmonize/plan.tsv (set, sample_id, run, r1, r2 (repo-relative raw fastqs), n_d, n_p, ko_per_pair)
Usage: ~/miniforge3/bin/python3 scripts/harmonize_plan.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
EXT = REPO / "data" / "external"
OUT = EXT / "harmonize"
KO_TARGET = 3.42e6
N_P = int(round(14.08e6 * 0.687, -4))
PICK = {"tara_pacific": 30, "emo_bon": 30, "jgi_flinkstrom": 20}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    y = pd.read_csv(REPO / "data" / "results" / "offset_causes" / "library_yield.csv").set_index("run")
    rng = np.random.default_rng(0)
    rows = []
    for st, n in PICK.items():
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        runs = pd.read_csv(EXT / st / "reads" / "runs.csv")
        runs = runs[runs["sample_id"].isin(smp.index) & runs["run_accession"].isin(y.index)]
        if st == "emo_bon":
            runs = runs[runs["sample_id"].map(smp["size_fraction"]) == "0.2-3"]
        if st == "jgi_flinkstrom":
            runs = runs[runs["sample_id"].map(smp["section"]) == "JGI_MontereyBay"]
        samples = runs["sample_id"].unique()
        keep = rng.choice(samples, min(n, len(samples)), replace=False)
        for _, r in runs[runs["sample_id"].isin(keep)].drop_duplicates("sample_id").iterrows():
            files = r["fastq_ftp"].split(";")
            r1 = [f for f in files if f.endswith("_1.fastq.gz")][0].rsplit("/", 1)[1]
            r2 = [f for f in files if f.endswith("_2.fastq.gz")][0].rsplit("/", 1)[1]
            yy = y.loc[r["run_accession"]]
            n_d = int(min(20e6, np.ceil(KO_TARGET / yy["ko_per_pair"] / yy["trim_keep"] / 1e4) * 1e4))
            rows.append({"set": st, "sample_id": r["sample_id"], "run": r["run_accession"], "r1": f"data/external/{st}/reads/fastq/{r1}",
                         "r2": f"data/external/{st}/reads/fastq/{r2}", "n_d": n_d, "n_p": N_P, "ko_per_pair": round(yy["ko_per_pair"], 4)})  # fmt: skip
    P = pd.DataFrame(rows)
    P.to_csv(OUT / "plan.tsv", sep="\t", index=False)
    print(P.groupby("set").agg(runs=("run", "size"), n_d_median=("n_d", "median"), n_d_min=("n_d", "min"), n_d_max=("n_d", "max")).to_string())
    print(f"n_p = {N_P:,}; mapping load ~ {(P['n_d'].sum() + 2 * len(P) * N_P) / 1e6 * 0.245:.0f} task-hours at 32 threads (0.245 h per M pairs)")


if __name__ == "__main__":
    main()
