#!/usr/bin/env python3
"""Coverage project R126: FAIRe samples that pass the R122 filters up to "at sea", runs in SRA / ENA / DDBJ not required.

Same filters as scripts/faire_candidates.py (sample, coordinates, full date, 2016 or later, surface or depth not given,
water medium, at sea or <= 5 km inland), stopping before the run step, so samples with reads elsewhere (JGI IMG, GSA,
...) stay in. No reanalysis removal; samples already used are kept. Assay is the study's FAIRe assay
(faire_candidates.assay_class; mixed studies count as metagenome); for metabarcoding studies the marker comes from
data/external/faire_candidates/study_markers.csv (scripts/faire_marker_classes.py).
User, 2026-12-14: use this set (16S studies 35,183, metagenome + mixed 14,547 study x sample rows) for the planning map.
Output: data/external/faire_candidates/at_sea_samples.csv.gz
Usage: ~/miniforge3/bin/python3 scripts/faire_at_sea.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts")]
import faire_candidates as fc  # noqa: E402
from build_seasonal_reference import LAND10, Coast  # noqa: E402

OUT = REPO / "data" / "external" / "faire_candidates" / "at_sea_samples.csv.gz"
BAD = (r"sediment|soil|mud|sand|host|tissue|biofilm|gut|feces|faeces|skin|mucus|sponge|coral tissue|fresh ?water|lake|"
       r"river|stream|pond|groundwater|wastewater|sludge|ice core|rock")


def main():
    D = fc.SNAP
    cols = ["internal_study_id", "samp_name", "samp_category", "decimalLongitude", "decimalLatitude", "eventDate",
            "env_medium", "env_local_scale", "minimumDepthInMeters", "maximumDepthInMeters"]
    s = pd.read_csv(D / "sampleMetadata.csv", dtype=str, usecols=cols)
    s = s.assign(internal_study_id=s.internal_study_id.str.split("|")).explode("internal_study_id")
    s = s.drop_duplicates(["internal_study_id", "samp_name"]).reset_index(drop=True)
    p = pd.read_csv(D / "projectMetadata.csv", dtype=str)
    p = p.assign(internal_study_id=p.internal_study_id.str.split("|")).explode("internal_study_id")
    cls = p.groupby("internal_study_id").apply(fc.assay_class)
    mk = pd.read_csv(REPO / "data" / "external" / "faire_candidates" / "study_markers.csv").set_index("internal_study_id")
    r = pd.read_csv(D / "experimentRunMetadata.csv", dtype=str, usecols=["internal_study_id", "samp_name", "seq_run_id"])
    r = r.assign(internal_study_id=r.internal_study_id.str.split("|")).explode("internal_study_id")
    r = r[r.seq_run_id.str.match(r"^[SED]RR\d+$", na=False)]
    nrun = r.groupby(["internal_study_id", "samp_name"]).size()

    keep = s.samp_category.eq("sample")
    s["lat"], s["lon"] = fc.num(s.decimalLatitude), fc.num(s.decimalLongitude)
    keep &= s.lat.between(-90, 90) & s.lon.between(-180, 180) & ~((s.lat == 0) & (s.lon == 0))
    ds = s.eventDate.where(~fc.missing(s.eventDate)).str.strip()
    s["date"] = pd.to_datetime(ds.where(ds.str.match(r"^\d{4}-\d{2}-\d{2}", na=False)).str[:10], errors="coerce")
    keep &= s.date.notna() & (s.date.dt.year >= 2016)
    depth = fc.num(s.maximumDepthInMeters).fillna(fc.num(s.minimumDepthInMeters))
    keep &= ~(depth > 10)
    med = (s.env_medium.fillna("") + " " + s.env_local_scale.fillna("")).str.lower()
    keep &= ~med.str.contains(BAD, regex=True)
    m = keep.to_numpy()
    coast = Coast(LAND10)
    ck = np.full(len(s), np.nan)
    ck[m] = coast.coast_km(s.lon[m].to_numpy(), s.lat[m].to_numpy())
    land = np.zeros(len(s), bool)
    land[m] = coast.on_land(s.lon[m].to_numpy(), s.lat[m].to_numpy())
    keep &= ~(land & (ck > 5))
    s = s[keep].copy()
    s["study_assay"] = s.internal_study_id.map(cls).fillna("unknown")
    s["has_16s"] = s.internal_study_id.map(mk.has_16s).fillna(False).astype(bool)
    s["has_18s"] = s.internal_study_id.map(mk.has_18s).fillna(False).astype(bool)
    s["runs"] = [nrun.get((i, n), 0) for i, n in zip(s.internal_study_id, s.samp_name)]
    s["event"] = s.lat.round(3).astype(str) + "_" + s.lon.round(3).astype(str) + "_" + s.date.dt.strftime("%Y%m%d")
    out = s[["internal_study_id", "samp_name", "lat", "lon", "date", "event", "study_assay", "has_16s", "has_18s", "runs"]]
    out.to_csv(OUT, index=False)
    mb = out.study_assay.eq("metabarcoding")
    print(f"at sea: {len(out):,} rows")
    print(f"  metagenome + mixed studies: {out.study_assay.isin(['metagenome', 'mixed']).sum():,}")
    print(f"  metabarcoding 16S: {(mb & out.has_16s).sum():,}; 18S: {(mb & out.has_18s).sum():,}; "
          f"both: {(mb & out.has_16s & out.has_18s).sum():,}")
    print(f"-> {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
