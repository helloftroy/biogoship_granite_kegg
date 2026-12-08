#!/usr/bin/env python3
"""Coverage project R121: which FAIRe-database studies could add samples (metagenomes first, metabarcoding mapped too).

Source: the strict FAIRe export (faired_database.md; default fair_ocean_agent/data/snapshots/faire_2026-12-04_strict).
Sample criteria (user, 2026-12-07):
  - a sample (not a control), coordinates, and a full date (day) in 2016 or later (Granite needs Sentinel-3 OLCI;
    flag: before 2016-04-26, the start of the OLCI archive)
  - surface: maximum depth (else minimum depth) <= 10 m; depth not given -> its own tier ("not given")
  - water from the sea: not on land by Natural Earth 10 m, or within 5 km of the coast (shoreline coordinates);
    env_medium not sediment / soil / host / biofilm / freshwater
  - runs in SRA / ENA / DDBJ (seq_run_id SRR / ERR / DRR); samples without runs counted apart (GSA, JGI)
  - bucket: filter AND extraction documented ("with": size_frac, filter_material or filter_name; and an extraction kit,
    lysis, separation or extraction note) or not ("without")
Assay per study: from projectMetadata assay_type / target_gene: metagenome (shotgun metagenomics), metabarcoding,
mixed, other (metatranscriptomics, culture, targeted only), unknown (no assay recorded). For unknown / mixed studies the
sample's runs decide wherever ENA run metadata is cached (scripts/faire_ena_strategy.py -> ena_runs.csv; all samples).
Reanalysis (R122): a study with > 50% of its samples also under another study and < 50% with runs in its own ENA project
is dropped; then each sample is kept once, under the study that owns its runs. Project id from ENA where FAIRe has none.
Study size counts site-days (distinct coordinates to 0.001 deg and date): samples sharing a place and day share a tile.
Reanalysis / overlap flags: a samp_name under more than one study; samples of sets already used (Bio-GO-SHIP
PRJNA656268, our Tara Pacific, EMO BON, JGI and Bio-GO-SHIP check sets, matched by BioSample).
Coverage gaps, per sample: coastal (<= 50 km from the coast), local winter (DJF north / JJA south, |lat| >= 23.5),
high latitude (|lat| >= 40), and the share of X10 reference tiles beyond the Bio-GO-SHIP p90 in the sample's 5 deg cell
(R120; nan where the cell has < 5 tiles). Study gap score = mean of the four shares.
Outputs: data/external/faire_candidates/{samples.csv, studies.csv, summary.txt}
Usage: ~/miniforge3/bin/python3 scripts/faire_candidates.py [--snapshot DIR]
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts")]
from build_seasonal_reference import LAND10, Coast  # noqa: E402

SNAP = REPO.parent / "fair_ocean_agent" / "data" / "snapshots" / "faire_2026-12-04_strict"
OUT = REPO / "data" / "external" / "faire_candidates"
TILES = REPO / "data" / "results" / "coverage_reference" / "distance_x10_ostia" / "tiles.csv"
OLCI_START = pd.Timestamp("2016-04-26")
ENA_CACHE = REPO / "data" / "external" / "faire_candidates" / "ena_runs.csv"
# studies checked by hand and left out (project id: reason)
EXCLUDE = {"PRJNA720393": "genome skimming of fish tissue (markets, landings), not water"}
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def missing(x: pd.Series) -> pd.Series:
    return x.isna() | x.str.strip().eq("") | x.str.lower().str.startswith(("missing", "not applicable", "not provided"), na=False)


def num(x: pd.Series) -> pd.Series:
    return pd.to_numeric(x.where(~missing(x)), errors="coerce")


def assay_class(g: pd.DataFrame) -> str:
    t = " ".join(g["assay_type"].fillna("").str.lower())
    mg = "metagenom" in t
    mb = "metabarcoding" in t or (~missing(g["target_gene"])).any()
    if mg and mb:
        return "mixed"
    if mg:
        return "metagenome"
    if mb:
        return "metabarcoding"
    if t.replace("missing: not provided", "").strip():
        return "other"
    return "unknown"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snapshot", type=Path, default=SNAP)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    D = a.snapshot
    say(f"Snapshot: {D.name}")
    cols = ["internal_study_id", "samp_name", "samp_category", "decimalLongitude", "decimalLatitude", "geo_loc_name", "eventDate",
            "env_broad_scale", "env_local_scale", "env_medium", "size_frac", "filter_material", "filter_name", "nucl_acid_ext_lysis",
            "nucl_acid_ext_sep", "nucl_acid_ext_kit", "nucl_acid_ext_method_additional", "minimumDepthInMeters", "maximumDepthInMeters"]  # fmt: skip
    s = pd.read_csv(D / "sampleMetadata.csv", dtype=str, usecols=cols)
    s["n_studies"] = s["internal_study_id"].str.count(r"\|") + 1
    s = s.assign(internal_study_id=s["internal_study_id"].str.split("|")).explode("internal_study_id")
    s = s.drop_duplicates(["internal_study_id", "samp_name"])
    shared = s.groupby("samp_name")["internal_study_id"].nunique()
    s["shared"] = (s["samp_name"].map(shared) > 1) | (s["n_studies"] > 1)
    p = pd.read_csv(D / "projectMetadata.csv", dtype=str)
    p = p.assign(internal_study_id=p["internal_study_id"].str.split("|")).explode("internal_study_id")
    r = pd.read_csv(D / "experimentRunMetadata.csv", dtype=str, usecols=["internal_study_id", "samp_name", "seq_run_id"])
    r = r.assign(internal_study_id=r["internal_study_id"].str.split("|")).explode("internal_study_id")
    r = r[r["seq_run_id"].str.match(r"^[SED]RR\d+$", na=False)]
    nrun = r.groupby(["internal_study_id", "samp_name"]).size()
    say(f"Samples (study x sample rows): {len(s):,}; studies {s['internal_study_id'].nunique():,}; project rows {len(p):,}; runs {len(r):,}")

    steps = []
    keep = s["samp_category"].eq("sample")
    steps.append(("sample, not control", keep.sum()))
    s["lat"], s["lon"] = num(s["decimalLatitude"]), num(s["decimalLongitude"])
    ok = s["lat"].between(-90, 90) & s["lon"].between(-180, 180) & ~((s["lat"] == 0) & (s["lon"] == 0))
    keep &= ok
    steps.append(("coordinates", keep.sum()))
    ds = s["eventDate"].where(~missing(s["eventDate"])).str.strip()
    full = ds.str.match(r"^\d{4}-\d{2}-\d{2}", na=False)
    s["date"] = pd.to_datetime(ds.where(full).str[:10], errors="coerce")
    keep &= s["date"].notna()
    steps.append(("full date (day)", keep.sum()))
    keep &= s["date"].dt.year >= 2016
    steps.append(("2016 or later", keep.sum()))
    s["before_olci"] = s["date"] < OLCI_START
    s["depth"] = num(s["maximumDepthInMeters"]).fillna(num(s["minimumDepthInMeters"]))
    s["depth_tier"] = np.where(s["depth"] <= 10, "surface", np.where(s["depth"].isna(), "not given", "deeper"))
    keep &= s["depth_tier"] != "deeper"
    steps.append(("surface (<= 10 m) or depth not given", keep.sum()))
    med = (s["env_medium"].fillna("") + " " + s["env_local_scale"].fillna("")).str.lower()
    bad = med.str.contains(r"sediment|soil|mud|sand|host|tissue|biofilm|gut|feces|faeces|skin|mucus|sponge|coral tissue|"
                           r"fresh ?water|lake|river|stream|pond|groundwater|wastewater|sludge|ice core|rock", regex=True)  # fmt: skip
    keep &= ~bad
    steps.append(("water, not sediment / host / freshwater", keep.sum()))
    coast = Coast(LAND10)
    s["coast_km"] = np.nan
    m = keep.to_numpy()
    s.loc[keep, "coast_km"] = coast.coast_km(s.loc[keep, "lon"].to_numpy(), s.loc[keep, "lat"].to_numpy())
    land = np.zeros(len(s), bool)
    land[m] = coast.on_land(s.loc[keep, "lon"].to_numpy(), s.loc[keep, "lat"].to_numpy())
    s["on_land"] = land
    keep &= ~(s["on_land"] & (s["coast_km"] > 5))
    steps.append(("at sea (or <= 5 km inland of the coastline)", keep.sum()))
    s["runs"] = [nrun.get((i, n), 0) for i, n in zip(s["internal_study_id"], s["samp_name"])]
    no_runs = keep & (s["runs"] == 0)
    keep &= s["runs"] > 0
    steps.append(("runs in SRA / ENA / DDBJ", keep.sum()))
    say("\nSample filter (study x sample rows left):")
    for k, v in steps:
        say(f"  {k:48s} {v:9,}")
    say(f"  left out for no runs (GSA, JGI, ...): {int(no_runs.sum()):,}")

    k = s[keep].copy()
    filt = ~missing(k["size_frac"]) | ~missing(k["filter_material"]) | ~missing(k["filter_name"])
    ext = ~missing(k["nucl_acid_ext_kit"]) | ~missing(k["nucl_acid_ext_lysis"]) | ~missing(k["nucl_acid_ext_sep"]) | \
        ~missing(k["nucl_acid_ext_method_additional"])  # fmt: skip
    k["bucket"] = np.where(filt & ext, "with", "without")
    k["filter_doc"], k["extract_doc"] = filt, ext
    cls = p.groupby("internal_study_id").apply(assay_class)
    k["assay"] = k["internal_study_id"].map(cls).fillna("unknown")
    k["assay_source"] = "FAIRe"
    pid = p.groupby("internal_study_id")["project_id"].agg(lambda v: " | ".join(sorted(set(";".join(v.dropna()).replace(" | ", ";").split(";")) - {""})))
    k["project_id"] = k["internal_study_id"].map(pid)
    k["reanalysis"] = False
    if ENA_CACHE.exists():  # ENA run metadata (scripts/faire_ena_strategy.py): assay per run, and each run's own study
        E = pd.read_csv(ENA_CACHE, dtype=str)
        E["kind"] = np.select([E["library_strategy"].eq("AMPLICON"),
                               E["library_strategy"].isin(["WGS", "WGA", "OTHER"]) & E["library_source"].eq("METAGENOMIC"),  # OTHER: as Tara Pacific
                               E["library_strategy"].eq("RNA-Seq") | E["library_source"].eq("METATRANSCRIPTOMIC")],
                              ["metabarcoding", "metagenome", "metatranscriptome"], "other")  # fmt: skip
        rr = r.merge(E[["run_accession", "kind", "study_accession", "secondary_study_accession"]], left_on="seq_run_id", right_on="run_accession")
        rr["project_id"] = rr["internal_study_id"].map(pid).fillna("")
        rr["own"] = [(a in q) or (b in q) for a, b, q in zip(rr["study_accession"].fillna("-"), rr["secondary_study_accession"].fillna("-"),
                                                           rr["project_id"])]  # fmt: skip
        g = rr.groupby(["internal_study_id", "samp_name"])
        sk = g["kind"].agg(lambda v: sorted(set(v.replace({"metatranscriptome": "other"}))))  # every kind of run the sample has
        own = g["own"].any()
        ena_study = g["study_accession"].agg(lambda v: v.value_counts().index[0] if v.notna().any() else np.nan)
        idx = pd.MultiIndex.from_arrays([k["internal_study_id"], k["samp_name"]])
        got = pd.Series(sk.reindex(idx).to_numpy(), index=k.index)
        fix = got.notna()
        k["assay"] = [g_ if isinstance(g_, list) else [a_] for g_, a_ in zip(got, k["assay"])]
        k.loc[fix, "assay_source"] = "ENA library_strategy"
        k["own_run"] = pd.Series(own.reindex(idx).to_numpy(), index=k.index).fillna(False).astype(bool)
        k["ena_study"] = pd.Series(ena_study.reindex(idx).to_numpy(), index=k.index)
        say(f"Assay from the runs' ENA library_strategy for {int(fix.sum()):,} of {len(k):,} samples; with more than one kind of run "
            f"(counted under each): {int(k['assay'].str.len().gt(1).sum()):,}")
        # Reanalysis (user, 2026-12-07): samples listed under more than one study; the study whose runs mostly belong to
        # other ENA projects (often several) is the reanalysis; the original is the one whose project the runs are in.
        st = k.groupby("internal_study_id").agg(shared=("shared", "mean"), own=("own_run", "mean"), n_ena=("ena_study", "nunique"))
        rean = st[(st["shared"] > 0.5) & (st["own"] < 0.5)].index
        k["reanalysis"] = k["internal_study_id"].isin(rean)
        say(f"Reanalysis studies (> 50% of samples shared, < 50% with runs in the study's own ENA project): {len(rean):,}, "
            f"{int(k['reanalysis'].sum()):,} samples; of them with runs from >= 2 ENA projects: {int((st.loc[rean, 'n_ena'] >= 2).sum())}")
        k["project_id"] = k["project_id"].where(~missing(k["project_id"].fillna("missing")), k["ena_study"])
    k["event"] = k["lat"].round(3).astype(str) + "_" + k["lon"].round(3).astype(str) + "_" + k["date"].dt.strftime("%Y%m%d")
    k["site"] = k["lat"].round(2).astype(str) + "_" + k["lon"].round(2).astype(str)
    k["jan1"] = (k["date"].dt.month == 1) & (k["date"].dt.day == 1)
    used = set()
    for st in ["tara_pacific", "emo_bon", "jgi_flinkstrom", "biogoship_check"]:
        f = REPO / "data" / "external" / st / "reads" / "runs.csv"
        if f.exists():
            used |= set(pd.read_csv(f, dtype=str)["sample_accession"].dropna())
    ex = k["project_id"].fillna("").apply(lambda v: any(e in v for e in EXCLUDE))
    say(f"Left out by hand ({', '.join(f'{x}: {y}' for x, y in EXCLUDE.items())}): {int(ex.sum()):,} samples")
    k = k[~ex].copy()
    k["already_used"] = k["samp_name"].isin(used) | k["project_id"].str.contains("PRJNA656268", na=False)
    n0 = len(k)
    k = k[~k["reanalysis"]].copy()
    if "own_run" in k:
        k = k.sort_values("own_run", ascending=False)
    k = k.drop_duplicates("samp_name").copy()
    k = k.explode("assay") if k["assay"].map(lambda v: isinstance(v, list)).any() else k
    say(f"Reanalysis studies out, then each sample once (its own-project study first): {n0:,} -> {len(k):,} samples")
    # coverage gaps
    k["coastal"] = k["coast_km"] <= 50
    mo = k["date"].dt.month
    k["winter"] = (k["lat"].abs() >= 23.5) & np.where(k["lat"] >= 0, mo.isin([12, 1, 2]), mo.isin([6, 7, 8]))
    k["high_lat"] = k["lat"].abs() >= 40
    T = pd.read_csv(TILES)
    T = T[T["set"] == "reference"]
    cell = lambda la, lo: (np.floor((lo + 180) / 5).astype(int) * 100 + np.floor((la + 90) / 5).astype(int))  # noqa: E731
    g = T.assign(c=cell(T["lat"], T["lon"])).groupby("c")["beyond_p90"].agg(["mean", "size"])
    g = g[g["size"] >= 5]["mean"]
    k["cell_gap"] = cell(k["lat"], k["lon"]).map(g)
    k["season"] = np.select([mo.isin([12, 1, 2]), mo.isin([3, 4, 5]), mo.isin([6, 7, 8])], ["DJF", "MAM", "JJA"], "SON")

    say(f"\nPassing samples: {len(k):,} in {k['internal_study_id'].nunique():,} studies; shared with another study {k['shared'].mean():.3f}; "
        f"already used {k['already_used'].sum():,}; before the OLCI archive {k['before_olci'].sum():,}")
    say("Samples by assay x bucket (surface / depth not given):")
    say(pd.crosstab(k["assay"], [k["depth_tier"], k["bucket"]], margins=True).to_string())
    say(f"Site-days (distinct coordinates to 0.001 deg and date): {k['event'].nunique():,}; dated 1 January (likely placeholder): "
        f"{k['jan1'].sum():,} samples")
    say("Studies:")
    say(k.groupby(["assay", "bucket"])["internal_study_id"].nunique().unstack().fillna(0).astype(int).to_string())

    cit = p.groupby("internal_study_id")["bibliographicCitation"].first()
    fac = p.groupby("internal_study_id")["study_factor"].first()
    plat = p.groupby("internal_study_id")["instrument"].agg(lambda v: " | ".join(sorted(set(v.dropna()) - {"missing: not provided"}))[:60])
    tg = p.groupby("internal_study_id")["target_gene"].agg(lambda v: " | ".join(sorted(set(v.dropna()) - {"missing: not provided", "not applicable"}))[:40])
    k["year"] = k["date"].dt.year
    S = k.groupby(["internal_study_id", "assay", "depth_tier"]).agg(
        n=("samp_name", "nunique"), events=("event", "nunique"), sites=("site", "nunique"),
        n_with=("bucket", lambda v: (v == "with").sum()), jan1=("jan1", "mean"),
        runs=("runs", "sum"), first=("date", "min"), last=("date", "max"), lat_min=("lat", "min"), lat_max=("lat", "max"),
        lon_min=("lon", "min"), lon_max=("lon", "max"), n_days=("date", "nunique"), coastal=("coastal", "mean"),
        winter=("winter", "mean"), high_lat=("high_lat", "mean"), cell_gap=("cell_gap", "mean"),
        median_coast_km=("coast_km", "median"), shared=("shared", "mean"), already_used=("already_used", "mean"),
        before_olci=("before_olci", "mean"), filter_doc=("filter_doc", "mean"), extract_doc=("extract_doc", "mean"),
        seasons=("season", lambda v: "".join(x[0] for x in ["DJF", "MAM", "JJA", "SON"] if x in set(v))),
        where=("geo_loc_name", lambda v: v.dropna().value_counts().index[0][:40] if v.notna().any() else ""),
    )  # fmt: skip
    S = S.reset_index(level=["assay", "depth_tier"])
    S["bucket"] = np.where(S["n_with"] >= S["n"] / 2, "with", "without")
    S["gap_score"] = S[["coastal", "winter", "high_lat", "cell_gap"]].mean(axis=1)
    S["project_id"] = S.index.map(pid)
    S["instrument"], S["target_gene"] = S.index.map(plat), S.index.map(tg)
    S["citation"] = S.index.map(cit).str[:120]
    S["study_factor"] = S.index.map(fac).str[:160]
    S = S.sort_values(["assay", "depth_tier", "bucket", "gap_score"], ascending=[True, False, True, False])
    S.round(3).to_csv(OUT / "studies.csv")
    k.drop(columns=["decimalLatitude", "decimalLongitude"]).to_csv(OUT / "samples.csv", index=False)

    say("\nStudies by size (site-days), assay x depth x bucket:")
    S["size"] = pd.cut(S["events"], [0, 9, 19, 49, 99, 1e9], labels=["1-9", "10-19", "20-49", "50-99", ">=100"])
    say(pd.crosstab([S["assay"], S["depth_tier"], S["bucket"]], S["size"]).to_string())
    say("Studies with >= 20 site-days: studies, samples, site-days")
    big = S[S["events"] >= 20]
    say(big.groupby(["assay", "depth_tier", "bucket"]).agg(studies=("n", "size"), samples=("n", "sum"), site_days=("events", "sum")).to_string())
    show = ["n", "events", "sites", "n_with", "first", "last", "jan1", "lat_min", "lat_max", "coastal", "winter", "high_lat", "cell_gap", "gap_score",
            "shared", "already_used", "seasons", "where", "project_id"]  # fmt: skip
    pd.set_option("display.width", 300)
    pd.set_option("display.max_colwidth", 40)
    for asy in ["metagenome", "mixed", "metabarcoding", "unknown"]:
        for dt in ["surface", "not given"]:
            for b in ["with", "without"]:
                x = big[(big["assay"] == asy) & (big["depth_tier"] == dt) & (big["bucket"] == b)].sort_values("gap_score", ascending=False)
                if not len(x):
                    continue
                say(f"\n== {asy}, depth {dt}, {b} filter + extraction: {len(x)} studies with >= 20 site-days, {x['n'].sum():,} samples, "
                    f"{x['events'].sum():,} site-days (top 25 by gap score)")
                y = x[show].head(25).copy()
                y["first"], y["last"] = y["first"].dt.strftime("%Y-%m"), y["last"].dt.strftime("%Y-%m")
                say(y.round(2).to_string())
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")
    say(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
