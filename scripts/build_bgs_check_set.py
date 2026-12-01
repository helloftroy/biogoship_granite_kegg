#!/usr/bin/env python3
"""R92: a processing check set. Bio-GO-SHIP libraries re-run through our Morrill pipeline, to measure the offset that
our processing (20 M-pair subsample, trimming, mapping, counting) adds against the Bio-GO-SHIP team's counts for the
very same libraries.

Only the NovaSeq 6000 cruises are public (PRJNA656268: AE1319, AMT28, BVAL46, C13.5/A13.5-2020, I07N-2018, I09N-2016,
NH1418, P18-2016); NovaSeq X cruises are not in SRA, so the platform contrast needs files from the Bio-GO-SHIP team.
Selection (libraries in the KO targets, one library per sample, paired):
  - 5 cruises: AMT28-2018, C13.5/A13.5-2020, I07N-2018, I09N-2016, P18-2016
  - 'small' (<= 18 M pairs: our 20 M subsample keeps the whole library, so any difference is processing) and
    'large' (>= 30 M pairs: processing + the depth cut), 8 each, as available
  - spread over C (eukaryote : prokaryote): the library nearest each of evenly spaced C values within each stratum
Library -> run: SRR-named libraries directly; others through the FAIRe experimentRunMetadata associatedSequences.

Input: ENA filereport of PRJNA656268 (--ena, a tsv from the ENA portal API, fields as in runs.csv)
Outputs: data/external/biogoship_check/{samples.csv, reads/runs.csv, selection.csv, source/ena_runs_PRJNA656268.tsv}
         in the layout of the external sets, so download_reads / map_reads / count_reads / pack run unchanged
         (SETS=biogoship_check).
Usage: ~/miniforge3/bin/python3 scripts/build_bgs_check_set.py --ena <path to filereport tsv> [--per-stratum 8]
"""

import argparse
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import ko_carrier as kc  # noqa: E402
from biogoship.tables import REPO_ROOT  # noqa: E402

OUT = REPO / "data" / "external" / "biogoship_check"
CRUISES = ["AMT28-2018", "C13.5/A13.5-2020", "I07N-2018", "I09N-2016", "P18-2016"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ena", type=Path, required=True)
    ap.add_argument("--per-stratum", type=int, default=8)
    a = ap.parse_args()
    ena = pd.read_csv(a.ena, sep="\t").set_index("run_accession")
    info = kc.libraries()
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv", index_col="sample_key")
    info = info[info["sample_key"].isin(ks.index) & info["cruise"].isin(CRUISES)]
    info = info[info.groupby("sample_key")["samp_name"].transform("size") == 1]  # one library per sample
    runs = pd.read_excel(REPO_ROOT / "FAIRe-NOAA_uci-ess-biogoship.xlsx", sheet_name="experimentRunMetadata", header=2)
    acc = runs.dropna(subset=["associatedSequences"]).drop_duplicates("samp_name").set_index("samp_name")["associatedSequences"]
    srr_of_samp = acc.str.extract(r"(SRR\d+)")[0]
    info["run"] = [lib if lib.startswith("SRR") else srr_of_samp.get(s) for lib, s in zip(info.index, info["samp_name"])]
    info = info.dropna(subset=["run"])
    info = info[info["run"].isin(ena.index)]
    info = info.join(ena[["read_count", "base_count", "library_layout", "instrument_model"]], on="run")
    info = info[info["library_layout"] == "PAIRED"]
    C = pd.read_csv(REPO / "data" / "targets" / "domain_split" / "C.csv", index_col="sample_key").iloc[:, 0]
    info["C"] = info["sample_key"].map(C)
    info = info.dropna(subset=["C"])
    info["stratum"] = np.select([info["read_count"] <= 18e6, info["read_count"] >= 30e6], ["small", "large"], "")
    print(f"candidates: {len(info)} libraries; small {(info['stratum'] == 'small').sum()}, large {(info['stratum'] == 'large').sum()}")
    print(pd.crosstab(info["cruise"], info["stratum"]).to_string())
    pick = []
    for s in ("small", "large"):
        g = info[info["stratum"] == s].sort_values("C")
        chosen = []
        for target in np.linspace(g["C"].min(), g["C"].max(), min(a.per_stratum, len(g))):  # evenly spaced C values
            rest = g.drop(chosen)
            chosen.append((rest["C"] - target).abs().idxmin())
        pick.append(g.loc[chosen])
    sel = pd.concat(pick)
    sel.index.name = "library"
    print(f"\nselected {len(sel)}:")
    print(sel[["sample_key", "cruise", "run", "read_count", "C", "stratum", "total"]].to_string())
    (OUT / "reads").mkdir(parents=True, exist_ok=True)
    (OUT / "source").mkdir(parents=True, exist_ok=True)
    shutil.copy(a.ena, OUT / "source" / "ena_runs_PRJNA656268.tsv")
    sel.to_csv(OUT / "selection.csv")
    samples = pd.DataFrame({"sample_id": sel.index, "biosample": "", "section": "BGS_" + sel["cruise"].str.replace("/", "_"),
                            "library": sel.index, "sample_key": sel["sample_key"].to_numpy(), "cruise": sel["cruise"].to_numpy(),
                            "stratum": sel["stratum"].to_numpy(), "depth_m": sel["depth_m"].to_numpy(), "reason": "kept"})  # fmt: skip
    samples.to_csv(OUT / "samples.csv", index=False)
    r = ena.loc[sel["run"]].reset_index()
    r.insert(0, "sample_id", sel.index.to_numpy())
    r.insert(1, "section", samples["section"].to_numpy())
    r["n_files"] = r["fastq_ftp"].str.count(";") + 1
    r["bytes_total"] = r["fastq_bytes"].astype(str).str.split(";").apply(lambda v: sum(int(x) for x in v))
    r["resolved_by"] = "bgs library"
    cols = ["sample_id", "section", "run_accession", "experiment_accession", "sample_accession", "library_layout", "instrument_model",
            "read_count", "base_count", "n_files", "bytes_total", "fastq_ftp", "fastq_bytes", "fastq_md5", "resolved_by", "sample_title"]  # fmt: skip
    r[cols].to_csv(OUT / "reads" / "runs.csv", index=False)
    print(f"\nwrote {OUT / 'reads' / 'runs.csv'}: {len(r)} runs, {r['bytes_total'].sum() / 1e9:.0f} GB full; "
          f"{(r['read_count'].clip(upper=20e6) * 2 * 150 * 0.5 / 1e9).sum():.0f} GB approx at the 20 M-pair subsample")  # fmt: skip


if __name__ == "__main__":
    main()
