#!/usr/bin/env python3
"""R122: the first new metagenome read set from the FAIRe candidates, in the external-set layout
(data/external/faire_metagenomes/{samples.csv, reads/runs.csv}), so cluster/download_reads.sbatch and
cluster/singlem_profile.sbatch run on it unchanged (SETS=faire_metagenomes).

Studies: metagenome samples of scripts/faire_candidates.py (after 2016, surface or depth not given, at sea, runs public,
reanalysis studies out, each sample once) in studies with >= MIN_SITE_DAYS site-days, not already used (Bio-GO-SHIP,
Tara Pacific, EMO BON, JGI sets). Runs: the sample's ENA runs with library_strategy WGS / WGA / OTHER and source
METAGENOMIC, Illumina, paired, >= 1 M read pairs (smaller "WGS" runs are amplicons or tests), with fastq on ENA
(long-read, single-end and small runs counted, not downloaded). Studies are re-checked for >= MIN_SITE_DAYS afterwards.
Usage: ~/miniforge3/bin/python3 scripts/build_faire_metagenome_set.py [--min-site-days 20]
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts")]
from faire_candidates import ENA_CACHE, OUT  # noqa: E402

SET = REPO / "data" / "external" / "faire_metagenomes"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-site-days", type=int, default=20)
    ap.add_argument("--min-pairs", type=float, default=1e6, help="smaller runs are amplicons or tests labelled WGS")
    a = ap.parse_args()
    k = pd.read_csv(OUT / "samples.csv", low_memory=False)
    k = k[(k["assay"] == "metagenome") & ~k["already_used"].astype(bool)]
    ev = k.groupby("internal_study_id")["event"].nunique()
    keep = ev[ev >= a.min_site_days].index
    k = k[k["internal_study_id"].isin(keep)].drop_duplicates("samp_name")
    E = pd.read_csv(ENA_CACHE, dtype=str)
    E = E[E["sample_accession"].isin(k["samp_name"]) & E["library_strategy"].isin(["WGS", "WGA", "OTHER"])
          & E["library_source"].eq("METAGENOMIC")]  # fmt: skip
    E = E.merge(k[["samp_name", "internal_study_id", "project_id", "event", "date", "lat", "lon", "depth_tier", "bucket"]],
                left_on="sample_accession", right_on="samp_name")  # fmt: skip
    good = E["instrument_model"].str.contains("Illumina|NextSeq|HiSeq|NovaSeq|MiSeq", na=False) & E["library_layout"].eq("PAIRED") \
        & E["fastq_ftp"].fillna("").str.contains("_1.fastq.gz") & E["fastq_ftp"].fillna("").str.contains("_2.fastq.gz") \
        & (E["read_count"].astype(float) >= a.min_pairs)  # fmt: skip
    print(f"{len(keep)} studies, {k['samp_name'].nunique():,} samples; metagenome runs {len(E):,}, Illumina paired with fastq {int(good.sum()):,}")
    print("left out:", E.loc[~good, ["instrument_model", "library_layout"]].value_counts().head(8).to_dict())
    R = E[good].copy()
    sd = R.groupby("internal_study_id")["event"].nunique()
    R = R[R["internal_study_id"].isin(sd[sd >= a.min_site_days].index)]
    print(f"after the run filters, studies still with >= {a.min_site_days} site-days: {R['internal_study_id'].nunique()}")
    R["fastq_ftp"] = R["fastq_ftp"].str.split(";").apply(lambda v: ";".join(x for x in v if x.endswith(("_1.fastq.gz", "_2.fastq.gz"))))
    keep_ix = lambda r: [i for i, x in enumerate(r.split(";")) if x.endswith(("_1.fastq.gz", "_2.fastq.gz"))]  # noqa: E731
    sel = [keep_ix(f) for f in E.loc[R.index, "fastq_ftp"]]
    for c in ("fastq_bytes", "fastq_md5"):
        R[c] = [";".join(v.split(";")[i] for i in ix) for v, ix in zip(R[c], sel)]
    R["n_files"] = 2
    R["bytes_total"] = R["fastq_bytes"].str.split(";").apply(lambda v: sum(int(x) for x in v))
    R["sample_id"], R["section"] = R["run_accession"], "FAIRE_" + R["project_id"].astype(str).str.split(" ").str[0]
    R["resolved_by"], R["sample_title"], R["experiment_accession"] = "faire candidates (R122)", R["samp_name"], ""
    R = R.sort_values("read_count", key=lambda v: v.astype(float))
    (SET / "reads").mkdir(parents=True, exist_ok=True)
    cols = ["sample_id", "section", "run_accession", "experiment_accession", "sample_accession", "library_layout", "instrument_model",
            "read_count", "base_count", "n_files", "bytes_total", "fastq_ftp", "fastq_bytes", "fastq_md5", "resolved_by", "sample_title"]  # fmt: skip
    R[cols].to_csv(SET / "reads" / "runs.csv", index=False)
    smp = R[["run_accession", "sample_accession", "internal_study_id", "project_id", "event", "date", "lat", "lon", "depth_tier", "bucket"]]
    smp.rename(columns={"run_accession": "sample_id"}).to_csv(SET / "samples.csv", index=False)
    rc = R["read_count"].astype(float)
    print(f"wrote {SET}: {len(R):,} runs from {R['sample_accession'].nunique():,} samples, {R['event'].nunique():,} site-days; "
          f"{R['bytes_total'].sum() / 1e12:.2f} TB; read pairs median {rc.median() / 1e6:.1f} M (10-90% {rc.quantile(.1) / 1e6:.1f}-"
          f"{rc.quantile(.9) / 1e6:.1f} M); {R['base_count'].astype(float).sum() / 1e9:,.0f} Gbp")
    print(R.groupby("project_id").agg(runs=("run_accession", "size"), samples=("sample_accession", "nunique"), site_days=("event", "nunique"),
                                      TB=("bytes_total", lambda v: round(v.sum() / 1e12, 3)),
                                      instrument=("instrument_model", lambda v: ", ".join(sorted(set(v))))).sort_values("site_days", ascending=False).to_string())  # fmt: skip


if __name__ == "__main__":
    main()
