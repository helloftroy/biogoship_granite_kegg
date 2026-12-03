#!/usr/bin/env python3
"""Seasonal reference draw (CLUSTER.md X10), step 3: the OLCI water scenes of each planned overpass.

Replaces scripts/search_products.py for this set: that one asks the catalogue once per site (30,000+ sites here),
while all points of one try share a known overpass. So one query per try (manifests/plan.csv): OL_2_WFR frames,
non-time-critical, newest processing, sensed from 4 min before to 4 min after the try's EFR frame, intersecting the
bounding box of the anchor's points (per point if the box crosses the antimeridian). Every site of the try is linked
to every frame found; download_tiles.py checks which frame actually covers each point (out_of_swath otherwise).

Writes manifests/site_products.csv and products.csv in the layout of search_products.py (no SLSTR pairing: the tiles
job runs with NO_SST=1 OSTIA_ONLY=1). Answers are cached in manifests/search_cache_seasonal.jsonl (resumable).
Public catalogue, no credentials.
Usage: python scripts/search_seasonal_products.py [--pause 1]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
from datetime import timedelta
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from biogoship import cdse  # noqa: E402
from biogoship.tables import parse_utc  # noqa: E402
from search_products import PRODUCT_FIELDS, SITE_PRODUCT_FIELDS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1] / "data" / "external" / "seasonal_reference"
PAD = timedelta(minutes=4)


def wfr(start, end, wkt: str) -> list[dict]:
    clauses = [
        "Collection/Name eq 'SENTINEL-3'",
        f"Attributes/OData.CSC.StringAttribute/any(att:att/Name eq 'productType' and att/OData.CSC.StringAttribute/Value eq '{cdse.OLCI_WFR}')",
        f"ContentDate/Start ge {cdse.odata_time(start)}",
        f"ContentDate/Start lt {cdse.odata_time(end)}",
        f"OData.CSC.Intersects(area=geography'SRID=4326;{wkt}')",
    ]
    params = {"$filter": " and ".join(clauses), "$orderby": "ContentDate/Start", "$top": "100",
              "$select": "Id,Name,ContentDate,ContentLength,Online"}  # fmt: skip
    page = cdse.http_json(f"{cdse.CATALOGUE_URL}?{urllib.parse.urlencode(params)}").get("value", [])
    return [r for r in (cdse.product_row(it) for it in page) if r["timeliness"] == "NT"]


def areas(lon, lat) -> list[str]:
    if lon.max() - lon.min() > 180:  # crosses the antimeridian: one point query each
        return [f"POINT({x:.5f} {y:.5f})" for x, y in zip(lon, lat)]
    x0, x1, y0, y1 = lon.min() - 0.05, lon.max() + 0.05, lat.min() - 0.05, lat.max() + 0.05
    return [f"POLYGON(({x0:.4f} {y0:.4f},{x1:.4f} {y0:.4f},{x1:.4f} {y1:.4f},{x0:.4f} {y1:.4f},{x0:.4f} {y0:.4f}))"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--pause", type=float, default=1.0)
    a = ap.parse_args()
    m = a.root / "manifests"
    P = pd.read_csv(a.root / "points.csv")
    plan = pd.read_csv(m / "plan.csv")
    sites = pd.read_csv(m / "biogoship_sites.csv")
    cache_path = m / "search_cache_seasonal.jsonl"
    cache = {}
    if cache_path.exists():
        for line in cache_path.read_text().splitlines():
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            cache[r["key"]] = r["products"]
    keys = plan["anchor"] + "|" + plan["season"] + plan["try"].astype(int).astype(str) + "|" + plan["efr_name"]
    todo = [i for i, k in enumerate(keys) if k not in cache]
    print(f"Tries: {len(plan):,}; cached {len(plan) - len(todo):,}; to search {len(todo):,}", flush=True)
    failed = 0
    with cache_path.open("a") as f:
        for n, i in enumerate(todo, start=1):
            r = plan.iloc[i]
            pts = P[P["anchor"] == r["anchor"]]
            t0, t1 = parse_utc(r["start_utc"]) - PAD, parse_utc(r["end_utc"]) + PAD
            try:
                found = []
                for wkt in areas(pts["lon"].to_numpy(), pts["lat"].to_numpy()):
                    found += wfr(t0, t1, wkt)
                    time.sleep(a.pause)
            except Exception as exc:  # noqa: BLE001
                failed += 1
                print(f"  {keys[i]}: search failed ({exc})", flush=True)
                continue
            found = cdse.newest_versions(list({p["product_id"]: p for p in found}.values()))
            cache[keys[i]] = found
            f.write(json.dumps({"key": keys[i], "products": found}) + "\n")
            f.flush()
            if n % 100 == 0:
                print(f"  searched {n:,}/{len(todo):,} tries", flush=True)
    if failed:
        sys.exit(f"{failed} try searches failed; outputs not written. Re-run: finished searches are cached.")

    sp, prods = [], {}
    tag = plan["season"] + plan["try"].astype(int).astype(str)
    sites["tag"] = sites["site_id"].str.rsplit("_", n=1).str[1]
    by = {k: g for k, g in sites.groupby(["section", "tag"])}
    for k, anc, tg in zip(keys, plan["anchor"], tag):
        g = by.get((anc, tg))
        for p in cache[k]:
            prods.setdefault(p["product_id"], {**p, "n_sites": 0, "gaps": []})
            for sid, t in zip(g["site_id"], g["time_utc"]):
                gap = (parse_utc(p["start_utc"]) - parse_utc(t)).total_seconds() / 3600
                sp.append({"site_id": sid, "product_id": p["product_id"], "product_name": p["product_name"],
                           "satellite": p["satellite"], "start_utc": p["start_utc"], "time_gap_hours": f"{gap:.2f}"})  # fmt: skip
                prods[p["product_id"]]["n_sites"] += 1
                prods[p["product_id"]]["gaps"].append(abs(gap))
    S = pd.DataFrame(sp, columns=SITE_PRODUCT_FIELDS).sort_values(["site_id", "start_utc"])
    S.to_csv(m / "site_products.csv", index=False)
    rows = [{**{k: v for k, v in p.items() if k != "gaps"}, "min_abs_gap_hours": f"{min(p['gaps']):.2f}", "sst_product_id": "",
             "sst_product_name": "", "sst_size_bytes": "", "sst_gap_minutes": "", "sst_relation": "none"} for p in prods.values()]  # fmt: skip
    R = pd.DataFrame(rows).reindex(columns=PRODUCT_FIELDS).sort_values("start_utc")
    R.to_csv(m / "products.csv", index=False)
    no = sum(1 for k in keys if not cache[k])
    print(f"Wrote {len(S):,} site-scene links and {len(R):,} OLCI scenes; tries with no WFR scene: {no:,} of {len(keys):,}; "
          f"scenes per try, mean {len(R) / max(len(keys) - no, 1):.2f}; total size {pd.to_numeric(R['size_bytes']).sum() / 1e12:.2f} TB "
          f"(full archives; the files mode fetches less)")  # fmt: skip


if __name__ == "__main__":
    main()
