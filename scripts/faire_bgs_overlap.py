#!/usr/bin/env python3
"""R122: FAIRe-database samples taken near a Bio-GO-SHIP sample in place and time (candidates for a metabarcoding <->
metagenome harmonization test, user 2026-12-07).

Bio-GO-SHIP: the KO-target samples (ko_samples.csv) with position and date from FAIRe-NOAA_uci-ess-biogoship.xlsx.
FAIRe export: every sample (any year; Granite is not needed for harmonization) with coordinates, a full date, depth
<= 30 m or not given, not a control, not Bio-GO-SHIP's own project (PRJNA656268). A match = within MAX_KM and MAX_DAYS
of a Bio-GO-SHIP sample. Assay per study from projectMetadata (as faire_candidates.assay_class) and, where cached, the
runs' ENA library_strategy (data/external/faire_candidates/ena_runs.csv).
Outputs: data/external/faire_candidates/bgs_overlap_{samples,studies}.csv; printed summary.
Usage: ~/miniforge3/bin/python3 scripts/faire_bgs_overlap.py [--km 50] [--days 3]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import BallTree

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import ko_carrier as kc  # noqa: E402
from biogoship.tables import REPO_ROOT  # noqa: E402
from faire_candidates import ENA_CACHE, OUT, SNAP, assay_class, missing, num  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--km", type=float, default=50)
    ap.add_argument("--days", type=float, default=3)
    a = ap.parse_args()
    L = kc.libraries()
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv", index_col="sample_key")
    L = L[L["sample_key"].isin(ks.index)]
    B = pd.read_excel(REPO_ROOT / "FAIRe-NOAA_uci-ess-biogoship.xlsx", sheet_name="sampleMetadata", header=2)
    B = B[["samp_name", "decimalLatitude", "decimalLongitude", "eventDate"]].merge(L[["samp_name", "sample_key", "cruise"]], on="samp_name")
    B["lat"], B["lon"] = pd.to_numeric(B["decimalLatitude"], errors="coerce"), pd.to_numeric(B["decimalLongitude"], errors="coerce")
    B["date"] = pd.to_datetime(B["eventDate"].astype(str).str[:10], errors="coerce")
    B = B.dropna(subset=["lat", "lon", "date"]).drop_duplicates("sample_key").reset_index(drop=True)
    print(f"Bio-GO-SHIP KO-target samples with position and date: {len(B):,} ({B['cruise'].nunique()} cruises)")

    cols = ["internal_study_id", "samp_name", "samp_category", "decimalLongitude", "decimalLatitude", "eventDate", "env_medium",
            "minimumDepthInMeters", "maximumDepthInMeters", "geo_loc_name"]  # fmt: skip
    s = pd.read_csv(SNAP / "sampleMetadata.csv", dtype=str, usecols=cols)
    s = s.assign(internal_study_id=s["internal_study_id"].str.split("|")).explode("internal_study_id").drop_duplicates(["internal_study_id", "samp_name"])
    s = s[s["samp_category"].eq("sample")]
    s["lat"], s["lon"] = num(s["decimalLatitude"]), num(s["decimalLongitude"])
    ds = s["eventDate"].where(~missing(s["eventDate"])).str.strip()
    s["date"] = pd.to_datetime(ds.where(ds.str.match(r"^\d{4}-\d{2}-\d{2}", na=False)).str[:10], errors="coerce")
    dep = num(s["maximumDepthInMeters"]).fillna(num(s["minimumDepthInMeters"]))
    s = s[s["lat"].between(-90, 90) & s["lon"].between(-180, 180) & s["date"].notna() & (dep.isna() | (dep <= 30))]
    s = s[~s["env_medium"].fillna("").str.lower().str.contains("sediment|soil|host|tissue|fresh ?water|lake|river")]
    p = pd.read_csv(SNAP / "projectMetadata.csv", dtype=str)
    p = p.assign(internal_study_id=p["internal_study_id"].str.split("|")).explode("internal_study_id")
    pid = p.groupby("internal_study_id")["project_id"].agg(lambda v: " | ".join(sorted(set(";".join(v.dropna()).split(";")) - {""})))
    s["project_id"] = s["internal_study_id"].map(pid).fillna("")
    s = s[~s["project_id"].str.contains("PRJNA656268")].reset_index(drop=True)

    tree = BallTree(np.radians(B[["lat", "lon"]].to_numpy()), metric="haversine")
    ind, dist = tree.query_radius(np.radians(s[["lat", "lon"]].to_numpy()), r=a.km / 6371.0, return_distance=True)
    rows = []
    for i, (ix, dd) in enumerate(zip(ind, dist)):
        if not len(ix):
            continue
        dt = (B["date"].to_numpy()[ix] - s["date"].to_numpy()[i]) / np.timedelta64(1, "D")
        ok = np.abs(dt) <= a.days
        for j, d_, t_ in zip(ix[ok], dd[ok], dt[ok]):
            rows.append((i, j, d_ * 6371.0, t_))
    if not rows:
        print("No matches.")
        return
    M = pd.DataFrame(rows, columns=["i", "j", "km", "days"])
    M = M.join(s[["internal_study_id", "samp_name", "project_id", "date", "lat", "lon", "geo_loc_name"]], on="i")
    M = M.join(B[["sample_key", "cruise"]], on="j")
    cls = p.groupby("internal_study_id").apply(assay_class)
    M["assay"] = M["internal_study_id"].map(cls).fillna("unknown")
    if ENA_CACHE.exists():
        E = pd.read_csv(ENA_CACHE, dtype=str)
        kind = E.groupby("sample_accession")["library_strategy"].agg(lambda v: "+".join(sorted(set(v.dropna()))))
        M["ena_strategy"] = M["samp_name"].map(kind)
    M.drop(columns=["i", "j"]).to_csv(OUT / "bgs_overlap_samples.csv", index=False)
    S = M.groupby("internal_study_id").agg(project_id=("project_id", "first"), assay=("assay", "first"),
                                           faire_samples=("samp_name", "nunique"), bgs_samples=("sample_key", "nunique"),
                                           cruises=("cruise", lambda v: ", ".join(sorted(set(v)))), median_km=("km", "median"),
                                           median_abs_days=("days", lambda v: np.median(np.abs(v))), first=("date", "min"),
                                           where=("geo_loc_name", lambda v: v.dropna().value_counts().index[0][:40] if v.notna().any() else ""))  # fmt: skip
    S = S.sort_values("bgs_samples", ascending=False)
    S.to_csv(OUT / "bgs_overlap_studies.csv")
    pd.set_option("display.width", 250)
    print(f"Matches within {a.km:g} km and {a.days:g} days: {M['samp_name'].nunique():,} FAIRe samples in {len(S)} studies, "
          f"{M['sample_key'].nunique():,} Bio-GO-SHIP samples")
    print(S.round(1).to_string())


if __name__ == "__main__":
    main()
