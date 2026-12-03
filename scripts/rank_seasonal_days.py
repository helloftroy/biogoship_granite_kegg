#!/usr/bin/env python3
"""Seasonal reference draw (CLUSTER.md X10), step 1: candidate overpasses per anchor, ranked by a cloud proxy.

The tiled product (OL_2_WFR) has no cloud attribute in the Copernicus catalogue, but the level-1 frame of the same
overpass (OL_1_EFR, same 3-minute frame) carries brightCover: the percentage of bright pixels (cloud, ice, glint) in
the frame (~1,200 km across). For each anchor (point 0 of data/external/seasonal_reference/points.csv) this lists
every daytime EFR frame over the anchor from START to END with brightCover <= MAX_BRIGHT (35; filtered by the catalogue),
non-time-critical only; if a season gets fewer than MIN_CANDIDATES (10) frames, the anchor is re-queried up to
FALLBACK_BRIGHT (70), so cloudy regions still get their least cloudy days. The planner (scripts/plan_seasonal_round.py) then tries the clearest frame per season first.

Public catalogue, no credentials. Each anchor's answer is cached in candidates_cache.jsonl, so a stopped run resumes.
Output: data/external/seasonal_reference/manifests/candidates.csv
  anchor, start_utc, end_utc, satellite, bright_cover, saline_cover, season (DJF / MAM / JJA / SON by UTC month)
Usage: python scripts/rank_seasonal_days.py [--max-bright 35 --fallback-bright 70 --start 2019-01-01 --end 2025-01-01 --pause 1]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from biogoship import cdse  # noqa: E402

ROOT = Path(__file__).resolve().parents[1] / "data" / "external" / "seasonal_reference"
SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}


def query(lon: float, lat: float, a, max_bright: float) -> list[dict]:
    clauses = [
        "Collection/Name eq 'SENTINEL-3'",
        "Attributes/OData.CSC.StringAttribute/any(att:att/Name eq 'productType' and att/OData.CSC.StringAttribute/Value eq 'OL_1_EFR___')",
        f"Attributes/OData.CSC.DoubleAttribute/any(att:att/Name eq 'brightCover' and att/OData.CSC.DoubleAttribute/Value le {max_bright:.1f})",
        f"ContentDate/Start ge {a.start}T00:00:00.000Z",
        f"ContentDate/Start lt {a.end}T00:00:00.000Z",
        f"OData.CSC.Intersects(area=geography'SRID=4326;POINT({lon:.5f} {lat:.5f})')",
    ]
    rows, skip = [], 0
    while True:
        params = {"$filter": " and ".join(clauses), "$orderby": "ContentDate/Start", "$top": str(cdse.PAGE_SIZE),
                  "$skip": str(skip), "$expand": "Attributes"}  # fmt: skip
        page = cdse.http_json(f"{cdse.CATALOGUE_URL}?{urllib.parse.urlencode(params)}").get("value", [])
        for it in page:
            at = {x["Name"]: x.get("Value") for x in it.get("Attributes", [])}
            name = it["Name"]
            if name[88:90] != "NT":
                continue
            rows.append({"start_utc": it["ContentDate"]["Start"], "end_utc": it["ContentDate"]["End"], "satellite": name[:3],
                         "bright_cover": at.get("brightCover"), "saline_cover": at.get("salineWaterCover"), "efr_name": name})  # fmt: skip
        if len(page) < cdse.PAGE_SIZE:
            return rows
        skip += cdse.PAGE_SIZE


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--max-bright", type=float, default=35.0)
    ap.add_argument("--fallback-bright", type=float, default=70.0,
                    help="Re-query an anchor up to this brightCover when a season has fewer than --min-candidates frames.")
    ap.add_argument("--min-candidates", type=int, default=10)
    ap.add_argument("--start", default="2019-01-01")
    ap.add_argument("--end", default="2025-01-01")
    ap.add_argument("--pause", type=float, default=1.0)
    ap.add_argument("--workers", type=int, default=3, help="Parallel catalogue requests.")
    a = ap.parse_args()
    P = pd.read_csv(a.root / "points.csv")
    A = P[P["point"] == 0].set_index("anchor")
    out = a.root / "manifests"
    out.mkdir(parents=True, exist_ok=True)
    cache_path = out / "candidates_cache.jsonl"
    key = lambda anc: f"{anc}|{a.start}|{a.end}|{a.max_bright}|{a.fallback_bright}|{a.min_candidates}"  # noqa: E731
    cache = {}
    if cache_path.exists():
        for line in cache_path.read_text().splitlines():
            r = json.loads(line)
            cache[r["key"]] = r["rows"]
    todo = [anc for anc in A.index if key(anc) not in cache]
    print(f"Anchors: {len(A)}; cached {len(A) - len(todo)}; to query {len(todo)}", flush=True)
    def one(anc):
        time.sleep(a.pause)
        try:
            rows = query(A.at[anc, "lon"], A.at[anc, "lat"], a, a.max_bright)
            n = pd.Series([SEASON[int(r["start_utc"][5:7])] for r in rows], dtype=object).value_counts()
            if any(n.get(s, 0) < a.min_candidates for s in ("DJF", "MAM", "JJA", "SON")):
                rows = query(A.at[anc, "lon"], A.at[anc, "lat"], a, a.fallback_bright)
            return anc, rows, None
        except Exception as exc:  # noqa: BLE001
            return anc, None, exc

    failed = 0
    with cache_path.open("a") as f, ThreadPoolExecutor(max_workers=a.workers) as pool:
        for i, (anc, rows, exc) in enumerate(pool.map(one, todo), start=1):
            if exc is not None:
                failed += 1
                print(f"  {anc}: failed ({exc})", flush=True)
                continue
            cache[key(anc)] = rows
            f.write(json.dumps({"key": key(anc), "rows": rows}) + "\n")
            f.flush()
            if i % 25 == 0:
                print(f"  {i}/{len(todo)} anchors queried", flush=True)
    if failed:
        sys.exit(f"{failed} anchors failed: re-run to retry them (cached anchors are skipped).")
    C = pd.concat([pd.DataFrame(cache[key(anc)]).assign(anchor=anc) for anc in A.index if cache[key(anc)]], ignore_index=True)
    C = C.drop_duplicates(["anchor", "efr_name"])
    C["season"] = pd.to_datetime(C["start_utc"]).dt.month.map(SEASON)
    cols = ["anchor", "start_utc", "end_utc", "satellite", "bright_cover", "saline_cover", "season", "efr_name"]
    C[cols].sort_values(["anchor", "start_utc"]).to_csv(out / "candidates.csv", index=False)
    n = C.groupby(["anchor", "season"]).size().unstack(fill_value=0).reindex(A.index, fill_value=0)
    print(f"Wrote {out / 'candidates.csv'}: {len(C):,} frames. Anchor-seasons with >= 1 candidate: {(n > 0).sum().sum()} of {n.size}")
    print("Candidates per anchor-season, quartiles:", n.stack().quantile([0.25, 0.5, 0.75]).to_dict())
    best = C.groupby(["anchor", "season"])["bright_cover"].min()
    print("Clearest frame per anchor-season, brightCover quartiles:", best.quantile([0.25, 0.5, 0.75]).to_dict())


if __name__ == "__main__":
    main()
