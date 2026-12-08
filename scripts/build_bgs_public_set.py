#!/usr/bin/env python3
"""Profiler test (R119): every public Bio-GO-SHIP library of the KO-target samples, as an external-style read set, so
cluster/download_reads.sbatch and cluster/singlem_profile.sbatch run on it unchanged (SETS=biogoship_public).

Public = in SRA under PRJNA656268 (the NovaSeq 6000 / older cruises; the NovaSeq X cruises are not in SRA, R92).
All libraries of a KO-target sample are kept (the KO targets sum a sample's libraries). Library -> run as in
build_bgs_check_set.py (SRR-named libraries directly, others through FAIRe experimentRunMetadata associatedSequences).
Pilot subset: the 16 libraries of the R92 check set (data/external/biogoship_check), flagged `pilot`.

Input: data/external/biogoship_check/source/ena_runs_PRJNA656268.tsv (ENA filereport, 2026-11-30)
Outputs: data/external/biogoship_public/{samples.csv, reads/runs.csv}
Usage: ~/miniforge3/bin/python3 scripts/build_bgs_public_set.py
"""

import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import ko_carrier as kc  # noqa: E402
from biogoship.tables import REPO_ROOT  # noqa: E402

OUT = REPO / "data" / "external" / "biogoship_public"
ENA = REPO / "data" / "external" / "biogoship_check" / "source" / "ena_runs_PRJNA656268.tsv"


def main():
    ena = pd.read_csv(ENA, sep="\t").set_index("run_accession")
    info = kc.libraries()
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv", index_col="sample_key")
    info = info[info["sample_key"].isin(ks.index)]
    runs = pd.read_excel(REPO_ROOT / "FAIRe-NOAA_uci-ess-biogoship.xlsx", sheet_name="experimentRunMetadata", header=2)
    acc = runs.dropna(subset=["associatedSequences"]).drop_duplicates("samp_name").set_index("samp_name")["associatedSequences"]
    srr_of_samp = acc.str.extract(r"(SRR\d+)")[0]
    # the run whose ENA library_name is this library; else the FAIRe sample's first run (R123: that fallback alone gave
    # the C13.5 v2 libraries their v1 partner's run, as v1 and v2 share a FAIRe sample)
    run_of_lib = ena.reset_index().drop_duplicates("library_name").set_index("library_name")["run_accession"]
    info["run"] = [lib if lib.startswith("SRR") else run_of_lib.get(lib, srr_of_samp.get(s)) for lib, s in zip(info.index, info["samp_name"])]
    n_all = info.groupby("cruise").size()
    info = info.dropna(subset=["run"])
    info = info[info["run"].isin(ena.index)]
    info = info.join(ena[["read_count", "base_count", "library_layout", "instrument_model"]], on="run")
    info = info[info["library_layout"] == "PAIRED"]
    pilot = set(pd.read_csv(REPO / "data" / "external" / "biogoship_check" / "reads" / "runs.csv")["run_accession"])
    info["pilot"] = info["run"].isin(pilot)
    info.index.name = "library"
    complete = info.groupby("sample_key").size() == ks.loc[info["sample_key"].unique(), "libraries"].reindex(
        info.groupby("sample_key").size().index)
    print(f"KO-target libraries by cruise (all / public paired):")
    print(pd.DataFrame({"all": n_all, "public": info.groupby("cruise").size()}).fillna(0).astype(int).to_string())
    print(f"public libraries {len(info):,} in {info['sample_key'].nunique():,} samples "
          f"({complete.sum():,} with every library public); pilot {info['pilot'].sum()}")
    (OUT / "reads").mkdir(parents=True, exist_ok=True)
    samples = pd.DataFrame({"sample_id": info.index, "biosample": "", "section": "BGS_" + info["cruise"].str.replace("/", "_"),
                            "library": info.index, "sample_key": info["sample_key"].to_numpy(), "cruise": info["cruise"].to_numpy(),
                            "depth_m": info["depth_m"].to_numpy(), "pilot": info["pilot"].to_numpy(), "reason": "kept"})  # fmt: skip
    samples.to_csv(OUT / "samples.csv", index=False)
    r = ena.loc[info["run"]].reset_index()
    r.insert(0, "sample_id", info.index.to_numpy())
    r.insert(1, "section", samples["section"].to_numpy())
    r["n_files"] = r["fastq_ftp"].str.count(";") + 1
    r["bytes_total"] = r["fastq_bytes"].astype(str).str.split(";").apply(lambda v: sum(int(x) for x in v))
    r["resolved_by"] = "bgs library"
    r["pilot"] = info["pilot"].to_numpy()
    cols = ["sample_id", "section", "run_accession", "experiment_accession", "sample_accession", "library_layout", "instrument_model",
            "read_count", "base_count", "n_files", "bytes_total", "fastq_ftp", "fastq_bytes", "fastq_md5", "resolved_by", "sample_title",
            "pilot"]  # fmt: skip
    r = r.sort_values(["pilot", "read_count"], ascending=[False, True])  # pilot first, then smallest first
    r[cols].to_csv(OUT / "reads" / "runs.csv", index=False)
    print(f"wrote {OUT / 'reads' / 'runs.csv'}: {len(r)} runs, {r['bytes_total'].sum() / 1e12:.2f} TB gzipped fastq; "
          f"read pairs median {r['read_count'].median() / 1e6:.1f} M (10-90% {r['read_count'].quantile(0.1) / 1e6:.1f}-"
          f"{r['read_count'].quantile(0.9) / 1e6:.1f} M); instruments {r['instrument_model'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
