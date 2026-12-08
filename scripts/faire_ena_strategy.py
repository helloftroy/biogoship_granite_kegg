#!/usr/bin/env python3
"""R121/R122 helper: ENA run metadata for every run of the FAIRe candidate samples: library_strategy / source (to tell
metagenomes from amplicons where the study records no assay or a mixed one), the run's own ENA study (to find
reanalysis studies, R122), and the fastq links, sizes and MD5s (for download lists).

Reads data/external/faire_candidates/samples.csv (from a first faire_candidates.py run) and the snapshot's
experimentRunMetadata.csv; queries the ENA portal search API in batches of 400 run accessions (POST, includeAccessions);
appends to data/external/faire_candidates/ena_runs.csv (runs already there are skipped). Then rerun faire_candidates.py.
Usage: ~/miniforge3/bin/python3 scripts/faire_ena_strategy.py
"""

import sys
import time
import urllib.parse
import urllib.request
from io import StringIO
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts")]
from faire_candidates import ENA_CACHE, OUT, SNAP  # noqa: E402

API = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = ("run_accession,study_accession,secondary_study_accession,sample_accession,library_strategy,library_source,"
          "library_selection,library_layout,instrument_model,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5")


def main():
    k = pd.read_csv(OUT / "samples.csv", dtype=str, usecols=["internal_study_id", "samp_name", "assay"])
    r = pd.read_csv(SNAP / "experimentRunMetadata.csv", dtype=str, usecols=["internal_study_id", "samp_name", "seq_run_id"])
    r = r.assign(internal_study_id=r["internal_study_id"].str.split("|")).explode("internal_study_id")
    r = r.merge(k, on=["internal_study_id", "samp_name"])
    runs = sorted(set(r["seq_run_id"][r["seq_run_id"].str.match(r"^[SED]RR\d+$", na=False)]))
    done = set(pd.read_csv(ENA_CACHE, dtype=str)["run_accession"]) if ENA_CACHE.exists() else set()
    todo = [x for x in runs if x not in done]
    print(f"{len(runs):,} runs of candidate samples; {len(todo):,} to fetch", flush=True)
    for i in range(0, len(todo), 400):
        batch = todo[i:i + 400]
        data = urllib.parse.urlencode({"result": "read_run", "includeAccessions": ",".join(batch), "fields": FIELDS,
                                       "format": "tsv", "limit": 0}).encode()  # fmt: skip
        for attempt in range(5):
            try:
                with urllib.request.urlopen(urllib.request.Request(API, data=data), timeout=120) as resp:
                    txt = resp.read().decode()
                break
            except Exception as exc:  # noqa: BLE001
                print(f"  batch {i}: {exc}; retry", flush=True)
                time.sleep(10 * (attempt + 1))
        else:
            sys.exit(f"ENA failed on batch {i}")
        got = pd.read_csv(StringIO(txt), sep="\t", dtype=str) if txt.strip() else pd.DataFrame(columns=FIELDS.split(","))
        missing = pd.DataFrame({"run_accession": sorted(set(batch) - set(got["run_accession"])), "library_strategy": "not in ENA"})
        out = pd.concat([got, missing], ignore_index=True)
        out.to_csv(ENA_CACHE, mode="a", header=not ENA_CACHE.exists(), index=False)
        print(f"  {i + len(batch):,}/{len(todo):,}: {len(got)} found", flush=True)
        time.sleep(1)
    E = pd.read_csv(ENA_CACHE, dtype=str)
    print(E.groupby(["library_strategy", "library_source"], dropna=False).size().sort_values(ascending=False).head(15).to_string())


if __name__ == "__main__":
    main()
