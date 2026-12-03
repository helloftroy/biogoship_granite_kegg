#!/usr/bin/env python3
"""Coverage project: points for a seasonal, cloud-free reference draw of Granite tiles (CLUSTER.md X10).

Successor of the X8 draw (scripts/build_ocean_reference.py, R111). X8 took one random day per anchor: 61% of the
imageable points were cloudy, each anchor saw one season, and almost no tile was coastal (41 of 1,810 within 50 km).
Here every anchor is visited in all four seasons, on the clearest overpasses the catalogue lists, and coasts get
their own stratum. Years are not a target: any day from 2019 to 2024 (both Sentinel-3 satellites) may be used.

Strata (one anchor = ANCHOR point + COMPANIONS more points; all points of an anchor are tiled on the same overpass):
  coastal  anchors uniform by area within BAND km of the coast (Natural Earth 10 m land; inland seas inside a land
           polygon such as the Caspian count as land), |lat| <= MAX_LAT. Companions uniform within RADIUS km, same band.
           Equal area within a narrow band = roughly equal weight per km of coastline.
  open     the X8 anchors and points as they are (data/external/ocean_reference/points.csv), a random subset of
           OPEN_ANCHORS of the 500 (seed), so X8's single-season tiles stay comparable point by point.

Per point: distance to the coast (km, to the nearest 10 m land vertex). The day of each (anchor, season) is chosen
later on the cluster: scripts/rank_seasonal_days.py (catalogue cloud proxy) and scripts/plan_seasonal_round.py.

Outputs (in git): data/external/seasonal_reference/points.csv
Usage: ~/miniforge3/bin/python3 scripts/build_seasonal_reference.py [--coastal-anchors 400 --open-anchors 250]
Needs ~/.local/share/cartopy/shapefiles/natural_earth/physical/ne_10m_land.shp
(https://naciscdn.org/naturalearth/10m/physical/ne_10m_land.zip).
"""

import argparse
import struct
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.path import Path as MPath
from sklearn.neighbors import BallTree

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data" / "external" / "seasonal_reference"
LAND10 = Path.home() / ".local/share/cartopy/shapefiles/natural_earth/physical/ne_10m_land.shp"
R_EARTH = 6371.0


def rings(path: Path) -> list[np.ndarray]:
    """Polygon rings of a Natural Earth shapefile (shape type 5), as figures/make_cruise_line.land_rings."""
    data, out, pos = path.read_bytes(), [], 100
    while pos < len(data):
        _, length = struct.unpack(">ii", data[pos:pos + 8])
        rec = data[pos + 8:pos + 8 + 2 * length]
        pos += 8 + 2 * length
        if struct.unpack("<i", rec[:4])[0] != 5:
            continue
        n_parts, n_points = struct.unpack("<ii", rec[36:44])
        parts = list(struct.unpack(f"<{n_parts}i", rec[44:44 + 4 * n_parts])) + [n_points]
        pts = np.frombuffer(rec[44 + 4 * n_parts:44 + 4 * n_parts + 16 * n_points], dtype="<f8").reshape(-1, 2)
        out += [pts[a:b] for a, b in zip(parts[:-1], parts[1:])]
    return out


class Coast:
    def __init__(self, path: Path):
        rs = rings(path)
        self.paths = [MPath(r) for r in rs]
        self.bbox = np.array([[r[:, 0].min(), r[:, 1].min(), r[:, 0].max(), r[:, 1].max()] for r in rs])
        v = np.vstack(rs)
        self.tree = BallTree(np.radians(v[:, ::-1]), metric="haversine")

    def coast_km(self, lon, lat):
        d, _ = self.tree.query(np.radians(np.c_[lat, lon]), k=1)
        return d[:, 0] * R_EARTH

    def on_land(self, lon, lat):
        pts = np.c_[lon, lat]
        land = np.zeros(len(pts), bool)
        for p, b in zip(self.paths, self.bbox):
            m = (lon >= b[0]) & (lon <= b[2]) & (lat >= b[1]) & (lat <= b[3]) & ~land
            if m.any():
                land[m] |= p.contains_points(pts[m])
        return land


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coastal-anchors", type=int, default=400)
    ap.add_argument("--open-anchors", type=int, default=250, help="Random subset of the 500 X8 anchors.")
    ap.add_argument("--companions", type=int, default=11)
    ap.add_argument("--radius-km", type=float, default=250.0)
    ap.add_argument("--band-km", type=float, nargs=2, default=(5.0, 100.0))
    ap.add_argument("--max-lat", type=float, default=70.0)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if not LAND10.exists():
        sys.exit(f"Missing {LAND10}: download https://naciscdn.org/naturalearth/10m/physical/ne_10m_land.zip")
    rng = np.random.default_rng(a.seed)
    C = Coast(LAND10)
    lo, hi = a.band_km

    def keep(lon, lat):
        d = C.coast_km(lon, lat)
        ok = (d >= lo) & (d <= hi) & (np.abs(lat) <= a.max_lat)
        ok[ok] = ~C.on_land(lon[ok], lat[ok])
        return ok, d

    # coastal anchors: uniform on the sphere, kept if in the band
    anchors = []
    while len(anchors) < a.coastal_anchors:
        z = rng.uniform(-1, 1, 20000)
        lon, lat = rng.uniform(-180, 180, 20000), np.degrees(np.arcsin(z))
        ok, d = keep(lon, lat)
        anchors += list(zip(lon[ok], lat[ok], d[ok]))
    anchors = anchors[: a.coastal_anchors]

    def in_cap(lon0, lat0, n):
        """n points uniform (by area) within radius of (lon0, lat0)."""
        th = a.radius_km / R_EARTH
        cz = rng.uniform(np.cos(th), 1, n)
        ang, phi = np.arccos(cz), rng.uniform(0, 2 * np.pi, n)
        la0, lo0 = np.radians(lat0), np.radians(lon0)
        lat = np.arcsin(np.sin(la0) * np.cos(ang) + np.cos(la0) * np.sin(ang) * np.cos(phi))
        lon = lo0 + np.arctan2(np.sin(phi) * np.sin(ang) * np.cos(la0), np.cos(ang) - np.sin(la0) * np.sin(lat))
        return (np.degrees(lon) + 180) % 360 - 180, np.degrees(lat)

    rows = []
    for i, (lon0, lat0, d0) in enumerate(anchors):
        aid = f"SR_C{i:04d}"
        pts = [(lon0, lat0, d0)]
        for _ in range(50):
            if len(pts) > a.companions:
                break
            lon, lat = in_cap(lon0, lat0, 200)
            ok, d = keep(lon, lat)
            pts += list(zip(lon[ok], lat[ok], d[ok]))
        for j, (lon, lat, d) in enumerate(pts[: a.companions + 1]):
            rows.append({"anchor": aid, "point": j, "stratum": "coastal", "lat": round(lat, 5), "lon": round(lon, 5),
                         "coast_km": round(d, 2), "x8_sample_id": ""})  # fmt: skip

    X8 = pd.read_csv(REPO / "data" / "external" / "ocean_reference" / "points.csv")
    pick = rng.choice(np.sort(X8["anchor"].unique()), a.open_anchors, replace=False)
    X = X8[X8["anchor"].isin(pick)].copy()
    X["coast_km"] = C.coast_km(X["lon"].to_numpy(), X["lat"].to_numpy()).round(2)
    amap = {v: f"SR_O{k:04d}" for k, v in enumerate(sorted(pick))}
    for r in X.itertuples():
        rows.append({"anchor": amap[r.anchor], "point": r.point, "stratum": "open", "lat": r.lat, "lon": r.lon,
                     "coast_km": r.coast_km, "x8_sample_id": r.sample_id})  # fmt: skip
    P = pd.DataFrame(rows)
    P["point_id"] = P["anchor"] + "_" + P["point"].astype(str).str.zfill(2)
    OUT.mkdir(parents=True, exist_ok=True)
    P.to_csv(OUT / "points.csv", index=False)
    g = P.groupby("stratum")
    print(f"Points: {len(P)} ({P['anchor'].nunique()} anchors): " + ", ".join(f"{s} {len(d)} in {d['anchor'].nunique()} anchors"
                                                                           for s, d in g))  # fmt: skip
    print("Points per anchor (min / median):", P.groupby("anchor").size().min(), P.groupby("anchor").size().median())
    print("Distance to coast, km, quartiles:", g["coast_km"].quantile([0.25, 0.5, 0.75]).unstack().round(1).to_string())
    print("Points by |lat| band (15 deg):")
    print(pd.crosstab((P["lat"].abs() // 15 * 15).astype(int), P["stratum"]).to_string())


if __name__ == "__main__":
    main()
