#!/usr/bin/env python3
"""Coverage project: the amplicon marker (16S / 18S) of each FAIRe candidate study, from all of its FAIRe text.

studies.csv keeps target_gene cut to 40 characters and has none for 175 metabarcoding studies, so the marker is read
here from every assay record of the study in the strict FAIRe export: projectMetadata target_gene, target_subfragment,
assay_name, primer names, and the run-level assay_name of experimentRunMetadata.
  16S: "16S" (not mitochondrial 16S), or a prokaryote primer / region name (515F, 806R, 926R, 341F, 785R, 27F, 338F,
       V4-V5, V3-V4, V1-V2, V1-V3)
  18S: "18S", V9, V8-V9, or a eukaryote primer name (TAReuk, 1380F, 1389F, 1391R, 1510R, Euk, 565F, 981R)
Studies with no 16S / 18S in FAIRe also get their ENA study title and description (ena_study_text.csv, fetched from
the ENA portal API for those projects, 2026-12-14).
A study can have both. Other markers (12S, COI, ITS, ...) without 16S / 18S -> "other"; no marker text -> "unknown".
Output: data/external/faire_candidates/study_markers.csv (internal_study_id, marker, has_16s, has_18s, text)
Usage: ~/miniforge3/bin/python3 scripts/faire_marker_classes.py
"""

import re
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
SNAP = REPO.parent / "fair_ocean_agent" / "data" / "snapshots" / "faire_2026-12-04_strict"
OUT = REPO / "data" / "external" / "faire_candidates" / "study_markers.csv"

R16 = re.compile(r"16S(?![^|]*mitochond)|515F|806R|926R|341F|785R|805R|\b27F\b|338F|V4-?V5|V3-?V4|V1-?V2|V1-?V3"
                 r"|prokaryot|bacteri", re.I)
R18 = re.compile(r"18S|\bV9\b|V8-?V9|TAReuk|1380F|1389F|1391R|1510R|\bEuk|565F|981R|eukaryot", re.I)
OTHER = re.compile(r"12S|COI|\bITS|28S|rbcL|CytB|D-loop|nifH|amoA|mcrA|23S|tufA|cbbL", re.I)
MISSING = re.compile(r"^\s*(missing|not applicable|not provided)", re.I)


def main():
    cols = ["internal_study_id", "assay_name", "target_gene", "target_subfragment", "pcr_primer_name_forward",
            "pcr_primer_name_reverse", "targetTaxonomicAssay"]
    p = pd.read_csv(SNAP / "projectMetadata.csv", dtype=str, usecols=cols)
    e = pd.read_csv(SNAP / "experimentRunMetadata.csv", dtype=str, usecols=["internal_study_id", "assay_name"])
    e = e.drop_duplicates()
    long = pd.concat([p.melt(id_vars="internal_study_id", value_name="v")[["internal_study_id", "v"]],
                      e.rename(columns={"assay_name": "v"})])
    long = long.dropna()
    long = long[~long.v.str.match(MISSING)]
    # the multi-assay project rows list every assay of a consortium (metagenomics, 16S, ...); keep each piece
    long["v"] = long.v.str.split("|")
    long = long.explode("v")
    long["v"] = long.v.str.strip()
    long = long[long.v.ne("") & ~long.v.str.match(MISSING)].drop_duplicates()
    text = long.groupby("internal_study_id").v.agg(" | ".join)
    cand = pd.read_csv(OUT.parent / "samples.csv", usecols=["internal_study_id", "project_id"], dtype=str)
    out = pd.DataFrame({"text": text}).reindex(sorted(set(text.index) | set(cand.internal_study_id))).fillna("")
    ena = pd.read_csv(OUT.parent / "ena_study_text.csv", dtype=str).fillna("")
    ena_text = {}
    for _, r in ena.iterrows():
        t = (r.study_title + " " + r.study_description).strip()
        ena_text[r.study_accession] = ena_text[r.secondary_study_accession] = t
    proj = cand.dropna().drop_duplicates().groupby("internal_study_id").project_id.agg(list)
    need = ~out.text.str.contains(R16) & ~out.text.str.contains(R18)
    for sid in out.index[need]:
        extra = " ".join(ena_text.get(x, "") for x in proj.get(sid, []))
        if extra:
            out.loc[sid, "text"] += " | ENA: " + extra
    out["has_16s"] = out.text.str.contains(R16)
    out["has_18s"] = out.text.str.contains(R18)
    out["has_other"] = out.text.str.contains(OTHER)
    out["marker"] = "unknown"
    out.loc[out.has_other, "marker"] = "other"
    out.loc[out.has_16s, "marker"] = "16S"
    out.loc[out.has_18s, "marker"] = "18S"
    out.loc[out.has_16s & out.has_18s, "marker"] = "16S+18S"
    out.reset_index()[["internal_study_id", "marker", "has_16s", "has_18s", "text"]].to_csv(OUT, index=False)
    print(out.marker.value_counts().to_string())
    print(f"-> {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
