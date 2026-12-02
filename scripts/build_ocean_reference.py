#!/usr/bin/env python3
"""R106 part 2: site manifests for an ocean-wide reference draw of Granite tiles (CLUSTER.md X8).

Random points over the ocean, weighted by area, at random days, put through the same tile pipeline as the external
sets (cluster/external_tiles.sbatch with SETS=ocean_reference, then cluster/external_embed.sbatch). Points come in
clusters so that neighbouring points share Sentinel-3 scenes and downloads: each anchor is a uniform random point on
the sphere (rejected on land, Natural Earth 110 m) at a uniform random day from 2016-06-01 to 2025-06-30, and gets
COMPANIONS more points uniform within a 400 km cap around it on the same day (also ocean only). Sampling time is local
solar noon (12:00 - lon/15 h UTC), as for the date-only external sets; run the search with MAX_DAYS=0.5 so each point
sees about one day of overpasses.

Every point is logged by the pipeline (site_tile_status.csv: scenes found, clear, cloudy, out of swath), which gives
the cloud / daylight filter separately from cruise coverage: a point with no clear tile is ocean the 80%-clear rule
cannot see that day.

Outputs (in git): data/external/ocean_reference/manifests/{biogoship_sites.csv, biogoship_samples.csv},
data/external/ocean_reference/points.csv
Usage: ~/miniforge3/bin/python3 scripts/build_ocean_reference.py [--anchors 500 --companions 11 --seed 0]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.path import Path as MPath

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "figures"))
from make_cruise_line import land_rings  # noqa: E402

OUT = REPO / "data" / "external" / "ocean_reference"
R_EARTH = 6371.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--anchors", type=int, default=500)
    ap.add_argument("--companions", type=int, default=11)
    ap.add_argument("--radius-km", type=float, default=400.0)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    rings = [MPath(r) for r in land_rings()]
    assert rings, "Natural Earth land shapefile missing"

    def ocean(lon, lat):
        pts = np.c_[lon, lat]
        land = np.zeros(len(pts), bool)
        for r in rings:
            land |= r.contains_points(pts)
        return ~land

    def uniform_sphere(n):
        z = rng.uniform(-1, 1, n)
        return rng.uniform(-180, 180, n), np.degrees(np.arcsin(z))

    def in_cap(lon0, lat0, n):
        """n points uniform (by area) within radius of (lon0, lat0)."""
        ang = a.radius_km / R_EARTH
        cosd = rng.uniform(np.cos(ang), 1, n)
        d, az = np.arccos(cosd), rng.uniform(0, 2 * np.pi, n)
        la0, lo0 = np.radians(lat0), np.radians(lon0)
        lat = np.arcsin(np.sin(la0) * np.cos(d) + np.cos(la0) * np.sin(d) * np.cos(az))
        lon = lo0 + np.arctan2(np.sin(az) * np.sin(d) * np.cos(la0), np.cos(d) - np.sin(la0) * np.sin(lat))
        return (np.degrees(lon) + 540) % 360 - 180, np.degrees(lat)

    days = pd.date_range("2016-06-01", "2025-06-30", freq="D")
    rows = []
    n_try = 0
    while len({r["anchor"] for r in rows}) < a.anchors:
        lon, lat = uniform_sphere(1)
        n_try += 1
        if not ocean(lon, lat)[0]:
            continue
        k = len({r["anchor"] for r in rows})
        day = days[rng.integers(len(days))]
        pts = [(lon[0], lat[0])]
        while len(pts) < 1 + a.companions:
            clo, cla = in_cap(lon[0], lat[0], 4 * a.companions)
            ok = ocean(clo, cla)
            pts += list(zip(clo[ok], cla[ok]))[: 1 + a.companions - len(pts)]
        for j, (x, y) in enumerate(pts):
            t = day + pd.Timedelta(hours=12 - x / 15)
            rows.append({"anchor": k, "point": j, "lat": round(y, 5), "lon": round(x, 5), "day": day.date().isoformat(),
                         "time_utc": t.strftime("%Y-%m-%dT%H:%M:%SZ")})  # fmt: skip
    P = pd.DataFrame(rows)
    P["sample_id"] = [f"REF_{a_:04d}_{p:02d}" for a_, p in zip(P["anchor"], P["point"])]
    P["site_id"] = "site_" + P["sample_id"]
    P["section"] = [f"REF_{a_:04d}" for a_ in P["anchor"]]
    (OUT / "manifests").mkdir(parents=True, exist_ok=True)
    P.to_csv(OUT / "points.csv", index=False)
    pd.DataFrame({"site_id": P["site_id"], "time_utc": P["time_utc"], "lat": P["lat"], "lon": P["lon"], "section": P["section"],
                  "n_samples": 1, "n_metagenome_samples": 0, "sample_ids": P["sample_id"]}).to_csv(
        OUT / "manifests" / "biogoship_sites.csv", index=False)  # fmt: skip
    pd.DataFrame({"sample_id": P["sample_id"], "biosample": "", "collection_time_utc": P["time_utc"], "lat": P["lat"],
                  "lon": P["lon"], "assay": "", "cruise_code": P["section"], "section": P["section"], "depth_m": "",
                  "sample_method": "", "expocode": "", "ocean": "", "temperature_c": "", "phosphate_umol_kg": "",
                  "nitrate_nitrite_umol_l": "", "site_id": P["site_id"]}).to_csv(OUT / "manifests" / "biogoship_samples.csv", index=False)  # fmt: skip
    print(f"{len(P)} points, {a.anchors} anchors ({n_try} anchor draws, ocean share {a.anchors / n_try:.3f}); "
          f"|lat| median {P['lat'].abs().median():.1f}; years {P['day'].str[:4].value_counts().sort_index().to_dict()}")


if __name__ == "__main__":
    main()
