#!/usr/bin/env python3
"""Seasonal reference draw (CLUSTER.md X10), step 2: plan the next round of overpasses to try. Offline.

State per (anchor, season), from what earlier rounds planned (manifests/plan.csv) and what the tiles job logged
(tile_log.csv, status 'valid' = clear tile):
  satisfied  >= MIN_CLEAR of the anchor's points have a clear tile in this season (any try)
  pending    a planned try is not searched yet (manifests/search_cache_seasonal.jsonl), or has scenes found
             (manifests/site_products.csv) that are not in tile_log yet: wait (scenes logged in product_log.csv as
             missing a file are skipped: the archive is incomplete, retrying cannot help)
  exhausted  MAX_TRIES tries made, or no candidate frame left
  to plan    otherwise: the next try = the candidate EFR frame (manifests/candidates.csv) of this season with the
             lowest brightCover that is at least MIN_GAP_DAYS from every earlier try (independent weather)
A try puts all points of the anchor on that overpass: one site per (point, season, try), site time = mid-frame;
search with MAX_DAYS 0.015 (+/- 22 min) so only that overpass is fetched (the other satellite passes ~40 min apart).

Rewrites manifests/biogoship_sites.csv and biogoship_samples.csv from plan.csv (all rounds; earlier sites keep their
ids, so download_tiles.py resumes) and writes manifests/anchor_season_status.csv. manifests/last_planned.txt holds the
number of tries planned this call and the number of pending (anchor, season) pairs (0 0 = nothing left to do).
--report only prints the state.
site_id = site_<point_id>_<season><try>, e.g. site_SR_C0007_03_JJA1.
Usage: python scripts/plan_seasonal_round.py [--min-clear 6 --max-tries 3 --min-gap-days 10]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / "data" / "external" / "seasonal_reference"
SEASONS = ["DJF", "MAM", "JJA", "SON"]


def days(t) -> np.ndarray:
    """UTC time strings -> days since 1970, independent of the datetime resolution pandas picks (ns in 1.x/2.x,
    us for parsed strings in 3.x: astype("int64") / 86400e9 was 1,000x off there, so no retry passed the gap test)."""
    ts = pd.to_datetime(pd.Series(t), utc=True)
    return ((ts - pd.Timestamp("1970-01-01", tz="UTC")) / pd.Timedelta(days=1)).to_numpy(float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--min-clear", type=int, default=6)
    ap.add_argument("--max-tries", type=int, default=3)
    ap.add_argument("--min-gap-days", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--report", action="store_true", help="Only print and write the status table; plan nothing.")
    a = ap.parse_args()
    m = a.root / "manifests"
    P = pd.read_csv(a.root / "points.csv")
    C = pd.read_csv(m / "candidates.csv")
    C["t"] = days(C["start_utc"])
    plan_path = m / "plan.csv"
    plan = pd.read_csv(plan_path) if plan_path.exists() else pd.DataFrame(
        columns=["anchor", "season", "try", "efr_name", "start_utc", "end_utc", "bright_cover", "round"])
    rnd = int(plan["round"].max()) + 1 if len(plan) else 1

    # per-site outcome of earlier tries
    sites = P.merge(plan, on="anchor") if len(plan) else P.iloc[:0].assign(season="", **{"try": 0})
    if len(sites):
        sites["site_id"] = "site_" + sites["point_id"] + "_" + sites["season"] + sites["try"].astype(int).astype(str)
    log = pd.read_csv(a.root / "tile_log.csv") if (a.root / "tile_log.csv").exists() else pd.DataFrame(columns=["site_id", "product_id", "status"])
    sp_path = m / "site_products.csv"
    sp = pd.read_csv(sp_path) if sp_path.exists() else pd.DataFrame(columns=["site_id", "product_id"])
    clear_sites = set(log.loc[log["status"] == "valid", "site_id"])
    logged = set(zip(log["site_id"], log["product_id"]))
    # scenes that can never be tiled (the archive lacks a file, e.g. geo_coordinates.nc) do not keep a try pending
    pl_path = a.root / "product_log.csv"
    broken = set()
    if pl_path.exists():
        pl = pd.read_csv(pl_path, dtype=str).fillna("")
        broken = set(pl.loc[(pl["status"] == "error") & pl["message"].str.contains("has no file", regex=False), "product_id"])
    pend_sites = {s for s, p in zip(sp["site_id"], sp["product_id"]) if (s, p) not in logged and p not in broken}
    searched = set()  # tries whose scene search is cached (scripts/search_seasonal_products.py)
    cache_path = m / "search_cache_seasonal.jsonl"
    if cache_path.exists():
        for line in cache_path.read_text().splitlines():
            try:
                searched.add(json.loads(line)["key"])
            except (json.JSONDecodeError, KeyError):
                continue
    if len(sites):
        sites["clear"] = sites["site_id"].isin(clear_sites)
        tkey = sites["anchor"] + "|" + sites["season"] + sites["try"].astype(int).astype(str) + "|" + sites["efr_name"]
        sites["pending"] = sites["site_id"].isin(pend_sites) | ~tkey.isin(searched)
        g = sites.groupby(["anchor", "season"])
        n_clear = g.apply(lambda d: d.loc[d["clear"], "point_id"].nunique())
        pending = g["pending"].any()
    else:
        n_clear = pending = pd.Series(dtype=float)

    rng = np.random.default_rng(a.seed + rnd)
    new, status = [], []
    for anc in P["anchor"].unique():
        for s in SEASONS:
            tried = plan[(plan["anchor"] == anc) & (plan["season"] == s)]
            nc = int(n_clear.get((anc, s), 0))
            st = None
            if nc >= a.min_clear:
                st = "satisfied"
            elif bool(pending.get((anc, s), False)):
                st = "pending"
            elif len(tried) >= a.max_tries:
                st = "exhausted"
            elif a.report:
                st = "to_plan"
            else:
                c = C[(C["anchor"] == anc) & (C["season"] == s)]
                if len(tried):
                    tt = days(tried["start_utc"])
                    gap = np.abs(c["t"].to_numpy()[:, None] - tt[None, :]).min(1)
                    c = c[gap >= a.min_gap_days]
                if not len(c):
                    st = "exhausted" if len(tried) else "no_candidate"
                else:
                    c = c.assign(_r=rng.random(len(c))).sort_values(["bright_cover", "_r"]).iloc[0]
                    new.append({"anchor": anc, "season": s, "try": len(tried) + 1, "efr_name": c["efr_name"],
                                "start_utc": c["start_utc"], "end_utc": c["end_utc"], "bright_cover": c["bright_cover"], "round": rnd})  # fmt: skip
                    st = "planned"
            status.append({"anchor": anc, "season": s, "stratum": P.loc[P["anchor"] == anc, "stratum"].iloc[0], "tries": len(tried),
                           "n_clear_points": nc, "state": st})  # fmt: skip
    S = pd.DataFrame(status)
    S.to_csv(m / "anchor_season_status.csv", index=False)
    if a.report:
        print(f"Status after {rnd - 1} rounds (report only):")
        print(pd.crosstab([S["stratum"]], S["state"]).to_string())
        print(S.pivot_table(index="stratum", columns="season", values="n_clear_points", aggfunc="median")[SEASONS].to_string())
        return
    plan = pd.concat([plan, pd.DataFrame(new)], ignore_index=True) if new else plan
    plan.to_csv(plan_path, index=False)
    (m / "last_planned.txt").write_text(f"{len(new)} {int((S['state'] == 'pending').sum())}\n")  # planned, pending

    # manifests for search_products.py / download_tiles.py (all rounds)
    X = P.merge(plan, on="anchor")
    t0, t1 = pd.to_datetime(X["start_utc"], utc=True), pd.to_datetime(X["end_utc"], utc=True)
    X["time_utc"] = (t0 + (t1 - t0) / 2).dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    X["sample_id"] = X["point_id"] + "_" + X["season"] + X["try"].astype(int).astype(str)
    X["site_id"] = "site_" + X["sample_id"]
    sites_out = pd.DataFrame({"site_id": X["site_id"], "time_utc": X["time_utc"], "lat": X["lat"], "lon": X["lon"],
                              "section": X["anchor"], "n_samples": 1, "n_metagenome_samples": 0, "sample_ids": X["sample_id"]})  # fmt: skip
    samples_out = pd.DataFrame({"sample_id": X["sample_id"], "biosample": "", "collection_time_utc": X["time_utc"], "lat": X["lat"],
                                "lon": X["lon"], "assay": "", "cruise_code": X["anchor"], "section": X["anchor"], "depth_m": "",
                                "sample_method": "", "expocode": "", "ocean": "", "temperature_c": "", "phosphate_umol_kg": "",
                                "nitrate_nitrite_umol_l": "", "site_id": X["site_id"]})  # fmt: skip
    sites_out.to_csv(m / "biogoship_sites.csv", index=False)
    samples_out.to_csv(m / "biogoship_samples.csv", index=False)

    print(f"Round {rnd}: planned {len(new)} tries ({len(new) * 12:,} sites approx.); manifests hold {len(sites_out):,} sites")
    print(pd.crosstab([S["stratum"]], S["state"]).to_string())
    print("Clear points per anchor-season (of 12), by stratum and season, median:")
    print(S.pivot_table(index="stratum", columns="season", values="n_clear_points", aggfunc="median")[SEASONS].to_string())


if __name__ == "__main__":
    main()
