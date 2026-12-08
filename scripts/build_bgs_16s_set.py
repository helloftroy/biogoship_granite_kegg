#!/usr/bin/env python3
"""R122: Bio-GO-SHIP's own 16S rRNA amplicons (PRJNA656268, library_name *_16S; MiSeq, paired; I07N-2018 and I09N-2016) as
an external-style read set (data/external/biogoship_16s/{samples.csv, reads/runs.csv}) for the metabarcoding <->
metagenome harmonization test: 443 of the 465 samples also have a public metagenome in biogoship_public. No other
FAIRe study sampled within 50 km and 3 days of a Bio-GO-SHIP sample (scripts/faire_bgs_overlap.py).
Usage: ~/miniforge3/bin/python3 scripts/build_bgs_16s_set.py   (queries the ENA filereport of PRJNA656268)
"""

import io
import urllib.request
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data" / "external" / "biogoship_16s"
URL = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA656268&result=read_run&format=tsv&limit=0&fields="
       "run_accession,experiment_accession,sample_accession,library_strategy,library_name,library_layout,instrument_model,"
       "read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5,sample_title")


def main():
    with urllib.request.urlopen(URL, timeout=120) as r:
        x = pd.read_csv(io.StringIO(r.read().decode()), sep="\t")
    a = x[(x["library_strategy"] == "AMPLICON") & x["library_name"].str.endswith("_16S")].copy()
    pub = pd.read_csv(REPO / "data" / "external" / "biogoship_public" / "reads" / "runs.csv")
    a["metagenome_run"] = a["sample_accession"].map(pub.drop_duplicates("sample_accession").set_index("sample_accession")["run_accession"])
    a["sample_id"] = a["library_name"]
    a["section"] = "BGS16S_" + a["library_name"].str.split("_").str[0]
    a["n_files"] = a["fastq_ftp"].str.count(";") + 1
    a["bytes_total"] = a["fastq_bytes"].astype(str).str.split(";").apply(lambda v: sum(int(i) for i in v))
    a["resolved_by"] = "ENA PRJNA656268 library_name *_16S"
    (OUT / "reads").mkdir(parents=True, exist_ok=True)
    cols = ["sample_id", "section", "run_accession", "experiment_accession", "sample_accession", "library_layout", "instrument_model",
            "read_count", "base_count", "n_files", "bytes_total", "fastq_ftp", "fastq_bytes", "fastq_md5", "resolved_by", "sample_title"]  # fmt: skip
    a[cols].to_csv(OUT / "reads" / "runs.csv", index=False)
    a[["sample_id", "run_accession", "sample_accession", "metagenome_run", "section"]].to_csv(OUT / "samples.csv", index=False)
    print(f"{len(a)} 16S runs, {a['metagenome_run'].notna().sum()} with a public metagenome; {a['bytes_total'].sum() / 1e9:.1f} GB; "
          f"reads median {a['read_count'].median():,.0f}")


if __name__ == "__main__":
    main()
