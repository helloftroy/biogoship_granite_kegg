#!/usr/bin/env python3
"""R95 addendum, part 2: the environment of every sample where a joint k = 8 state is >= 0.5 of the row ("dominant"),
over all four datasets, to check whether environment-based state names hold sample by sample.

One row per NMF row (weights_k8.csv). Variables, measured where available:
  temperature  Bio-GO-SHIP in-situ CTD; Tara underway TSG / handheld CTD (2 m); EMO BON logsheet sea_surf_temp
  salinity     Bio-GO-SHIP in-situ; Tara TSG / CTD; EMO BON logsheet
  nitrate      Bio-GO-SHIP in-situ nitrate+nitrite; Tara discrete; EMO BON logsheet nitrate
  phosphate    Bio-GO-SHIP in-situ; Tara discrete; EMO BON logsheet
  chlorophyll  Bio-GO-SHIP PISCES model (in-situ chl exists for only 178 samples); Tara underway ACS / satellite;
               EMO BON logsheet (extracted fluorometric)
  MLD          GLORYS12 mixed-layer depth (mlotst) at the sample's position and day, every dataset (P1 for the external sets)
  m_*          GLORYS12 / PISCES temperature, salinity, nitrate, phosphate, chlorophyll at the sample, every dataset
  |latitude|, distance to the nearest coast (Natural Earth 110 m land; small islands missing), size fraction
External sets: scripts/external_env.py (data/external/targets/external_env_insitu.csv). JGI has position only.
Sample values are averaged into the NMF row they belong to (as the genus shares were, scripts/joint_nmf.py).

Outputs: data/results/joint_nmf/{row_environment.csv, state_profiles.csv, state_profiles.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/state_profiles.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts"), str(REPO / "figures")]
import main_model as mm  # noqa: E402
from make_cruise_line import land_rings  # noqa: E402
from state_environment import ORDER, NAMES, coast_km, xyz  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "joint_nmf"
EXT = REPO / "data" / "external"
SETS = {"emo_bon": "EMO BON", "jgi_flinkstrom": "JGI", "tara_pacific": "Tara Pacific"}
VARS = ["temperature_c", "salinity", "nitrate_umol_l", "phosphate_umol_l", "chl_mg_m3", "mld_m", "abs_lat", "coast_km",
        "m_temperature_c", "m_salinity", "m_nitrate", "m_phosphate", "m_chl"]
# model values (GLORYS12 / PISCES at the sample's position, day and depth), same extractor for every dataset:
# Bio-GO-SHIP data/model_fields/, external sets data/model_fields_external/ (CLUSTER.md P1)
MODEL = {"glorys_thetao": "m_temperature_c", "glorys_so": "m_salinity", "pisces_no3": "m_nitrate", "pisces_po4": "m_phosphate",
         "pisces_chl": "m_chl", "glorys_mlotst": "mld_m", "pisces_si": "m_silicate", "pisces_o2": "m_oxygen",
         "pisces_nppv": "m_npp", "glorys_zos": "m_ssh", "pisces_fe": "m_iron", "pisces_ph": "m_ph", "pisces_spco2": "m_pco2",
         "glorys_uo": "_uo", "glorys_vo": "_vo"}
# Bio-GO-SHIP only (scripts/extract_history_fields.py, R27): recent history around the sample
HIST = ["mld_max30", "sst_change14", "wind_mean14", "ssh_gradient", "eke30"]
EXTRA = ["m_silicate", "m_oxygen", "m_npp", "m_ssh", "m_current", "m_iron", "m_ph", "m_pco2"] + HIST
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def bgs_rows():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    rows = d["rows"].drop_duplicates("sample_id")
    ins = REPO / "data" / "results" / "insitu"
    s = pd.DataFrame({"sample_id": rows["sample_id"].to_numpy(), "tile_key": rows["tile_key"].to_numpy(),
                      "lat": rows["sample_lat"].to_numpy(float), "lon": rows["sample_lon"].to_numpy(float)})  # fmt: skip
    for v, f in (("temperature_c", "temperature"), ("salinity", "salinity"), ("nitrate_umol_l", "nitrate"), ("phosphate_umol_l", "phosphate")):
        t = pd.read_csv(ins / f"targets_{f}.csv", index_col="sample_key")[f]
        s[v] = t.reindex(s["sample_id"]).to_numpy()
    # phosphate / nitrate targets are log10 in the target files? check against the tile values in unit
    u = d["unit"]
    s["po4_unit"] = u["phosphate_umol_kg"].reindex(s["tile_key"]).to_numpy(float)
    s["no3_unit"] = u["nitrate_nitrite_umol_l"].reindex(s["tile_key"]).to_numpy(float)
    mf = pd.read_csv(REPO / "data" / "model_fields" / "sample_model_fields.csv", index_col="sample_id")
    s["chl_mg_m3"] = mf["pisces_chl"].reindex(s["sample_id"]).to_numpy()
    for a, b_ in MODEL.items():
        s[b_] = mf[a].reindex(s["sample_id"]).to_numpy()
    h = pd.read_csv(REPO / "data" / "model_fields" / "sample_history_fields.csv", index_col="sample_id")
    for v in HIST:
        s[v] = h[v].reindex(s["sample_id"]).to_numpy()
    s["row"] = "BGS|" + s["tile_key"].astype(str)
    s["frac"] = "0.2+"
    return s


MF = pd.read_csv(REPO / "data" / "model_fields_external" / "sample_model_fields.csv", index_col="sample_id")


def ext_rows():
    env = pd.read_csv(EXT / "targets" / "external_env_insitu.csv").set_index("sample_key")
    out = []
    for st, lab in SETS.items():
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        e = pd.read_csv(EXT / st / "embeddings_sst_l4" / "sample_embeddings.csv")
        e = e[e["is_best"] == 1].drop_duplicates("sample_id").set_index("sample_id")["embedding_row"]
        frac = smp["size_fraction"].astype(str) if "size_fraction" in smp else pd.Series("", index=smp.index)
        k = smp.index[smp.index.isin(e.index)]
        s = pd.DataFrame({"sample_id": k, "lat": smp.loc[k, "lat"].to_numpy(float), "lon": smp.loc[k, "lon"].to_numpy(float),
                          "row": [f"{lab}|{e[x]}|{frac.get(x, '')}" for x in k], "frac": frac.reindex(k).to_numpy()})  # fmt: skip
        for v in ("temperature_c", "salinity", "nitrate_umol_l", "phosphate_umol_l", "chl_mg_m3"):
            s[v] = env[v].reindex(k).to_numpy() if v in env else np.nan
        for a, b_ in MODEL.items():
            s[b_] = MF[a].reindex(k).to_numpy()
        out.append(s)
    return pd.concat(out, ignore_index=True)


def main():
    W = pd.read_csv(OUT / "weights_k8.csv", index_col="__row")
    ring = np.vstack(land_rings())
    tree = cKDTree(xyz(ring[:, 1], ring[:, 0]))
    b = bgs_rows()
    say("Bio-GO-SHIP phosphate: target file vs tile (unit) value, first 5: "
        + str(b[["phosphate_umol_l", "po4_unit", "nitrate_umol_l", "no3_unit"]].dropna().head().round(3).values.tolist()))
    # use the tile-level in-situ values the models use (unit), which are in umol/kg and umol/L
    b["phosphate_umol_l"], b["nitrate_umol_l"] = b["po4_unit"], b["no3_unit"]
    S = pd.concat([b.drop(columns=["po4_unit", "no3_unit", "tile_key"]), ext_rows()], ignore_index=True)
    S["m_current"] = np.hypot(S["_uo"], S["_vo"])
    S["m_iron"] = S["m_iron"] * 1e3  # mmol m-3 -> nmol/L
    S["abs_lat"] = S["lat"].abs()
    S["coast_km"] = coast_km(S["lat"].to_numpy(float), S["lon"].to_numpy(float), tree)
    R = S.groupby("row")[VARS + EXTRA].mean()
    R["frac"] = S.groupby("row")["frac"].first()
    R = W.join(R, how="left")
    F = R[ORDER]
    R["dominant"] = F.idxmax(1).where(F.max(1) >= 0.5, "none")
    R["top_frac"] = F.max(1)
    R.round(4).to_csv(OUT / "row_environment.csv")
    say(f"{len(R)} rows; rows with environment: " + ", ".join(f"{v} {R[v].notna().sum()}" for v in VARS))
    say()
    say("Dominant (>= 0.5) rows per state and dataset:")
    say(pd.crosstab(R["dominant"], R["set"], margins=True).reindex(ORDER + ["none", "All"]).rename(index=NAMES).to_string())
    say()
    rows = []
    for c in ORDER:
        g = R[R["dominant"] == c]
        r = {"state": c, "name": NAMES[c], "n_dominant": len(g),
             "by_set": "; ".join(f"{k} {v}" for k, v in g["set"].value_counts().items()),
             "by_fraction": "; ".join(f"{k} {v}" for k, v in g["frac"].fillna("?").value_counts().items())}  # fmt: skip
        for v in VARS:
            x = g[v].dropna()
            r[f"{v}_n"] = len(x)
            for q, lab in ((0.1, "p10"), (0.5, "median"), (0.9, "p90")):
                r[f"{v}_{lab}"] = x.quantile(q) if len(x) else np.nan
            r[f"{v}_min"], r[f"{v}_max"] = (x.min(), x.max()) if len(x) else (np.nan, np.nan)
        rows.append(r)
    P = pd.DataFrame(rows)
    P.round(4).to_csv(OUT / "state_profiles.csv", index=False)
    for c in ORDER:
        p = P.set_index("state").loc[c]
        say(f"{c} {NAMES[c]}: n = {p['n_dominant']} ({p['by_set']}; size fraction {p['by_fraction']})")
        for v in VARS:
            if p[f"{v}_n"]:
                say(f"   {v:17s} n {p[f'{v}_n']:4d}  median {p[f'{v}_median']:9.3f}  p10-p90 {p[f'{v}_p10']:9.3f} - {p[f'{v}_p90']:9.3f}"
                    f"  min-max {p[f'{v}_min']:9.3f} - {p[f'{v}_max']:9.3f}")  # fmt: skip
        say()
    # each candidate name as explicit thresholds: share of the dominant rows (with that variable) that meet each
    crit = {"c4": [("temperature >= 25 C", "temperature_c", lambda x: x >= 25), ("nitrate < 1 umol/L", "nitrate_umol_l", lambda x: x < 1),
                   ("chl < 0.2 mg/m3", "chl_mg_m3", lambda x: x < 0.2), ("|lat| < 30", "abs_lat", lambda x: x < 30)],
            "c1": [("salinity >= 35.5", "salinity", lambda x: x >= 35.5), ("chl < 0.1 mg/m3", "chl_mg_m3", lambda x: x < 0.1),
                   ("nitrate < 1 umol/L", "nitrate_umol_l", lambda x: x < 1), ("20 <= |lat| <= 35", "abs_lat", lambda x: (x >= 20) & (x <= 35)),
                   ("coast > 500 km", "coast_km", lambda x: x > 500)],
            "c3": [("14-19 C", "temperature_c", lambda x: (x >= 14) & (x <= 19)), ("MLD >= 30 m", "mld_m", lambda x: x >= 30),
                   ("30 <= |lat| <= 35", "abs_lat", lambda x: (x >= 30) & (x <= 35))],
            "c2": [("temperature < 10.5 C", "temperature_c", lambda x: x < 10.5), ("phosphate >= 0.3", "phosphate_umol_l", lambda x: x >= 0.3),
                   ("nitrate >= 1", "nitrate_umol_l", lambda x: x >= 1), ("chl >= 0.25", "chl_mg_m3", lambda x: x >= 0.25),
                   ("|lat| >= 45", "abs_lat", lambda x: x >= 45)],
            "c7": [("11-15 C", "temperature_c", lambda x: (x >= 11) & (x <= 15)), ("MLD < 15 m", "mld_m", lambda x: x < 15),
                   ("40 <= |lat| <= 55", "abs_lat", lambda x: (x >= 40) & (x <= 55)), ("coast > 500 km", "coast_km", lambda x: x > 500)],
            "c6": [("coast < 50 km", "coast_km", lambda x: x < 50), ("size fraction 3-200 um", "frac", lambda x: x == "3-200")],
            "c8": [("coast < 100 km", "coast_km", lambda x: x < 100), ("30 <= |lat| <= 55", "abs_lat", lambda x: (x >= 30) & (x <= 55)),
                   ("temperature < 21 C", "temperature_c", lambda x: x < 21), ("model temperature < 21 C", "m_temperature_c", lambda x: x < 21)]}  # fmt: skip
    say("Measured vs model at the same rows (Pearson r, median measured - model, n):")
    for a, b_ in (("temperature_c", "m_temperature_c"), ("salinity", "m_salinity"), ("nitrate_umol_l", "m_nitrate"),
                  ("phosphate_umol_l", "m_phosphate"), ("chl_mg_m3", "m_chl")):  # fmt: skip
        for st in ("Bio-GO-SHIP", "Tara Pacific", "EMO BON"):
            x = R.loc[R["set"] == st, [a, b_]].dropna()
            if a == "chl_mg_m3" and st == "Bio-GO-SHIP":
                continue  # Bio-GO-SHIP chl_mg_m3 is the model value itself
            if len(x) > 5:
                say(f"   {a:17s} {st:13s} r {x[a].corr(x[b_]):.2f}  median diff {(x[a] - x[b_]).median():+.3f}  n {len(x)}")
    say()
    say("Candidate names as thresholds: dominant rows meeting each (with that variable measured)")
    for c, cl in crit.items():
        g = R[R["dominant"] == c]
        for lab, v, f in cl:
            x = g[v].dropna()
            say(f"   {c} {NAMES[c]:24s} {lab:26s} {int(f(x).sum()):4d} / {len(x):4d} = {f(x).mean() * 100 if len(x) else float('nan'):5.1f} %")
        both = np.ones(len(g), bool)
        for lab, v, f in cl:
            vv = g[v]
            both &= (~vv.notna() | f(vv.where(vv.notna(), 0) if v != "frac" else vv.fillna(""))).to_numpy() if v != "frac" else f(vv.fillna("")).to_numpy()
        say(f"   {c} all criteria (missing counts as met): {both.sum()} / {len(g)}")
    # how cleanly each variable separates the states: rank eta^2 (Kruskal-Wallis) over dominant rows of the seven states
    # with >= 10 dominant rows (c5 has 1), and the per-state medians
    from scipy.stats import kruskal

    say()
    say("Separation of the states by each variable (dominant rows, states with >= 10 rows with the variable): "
        "rank eta^2 = (H - k + 1) / (n - k); per-state median (n)")
    sep = []
    for v in VARS + EXTRA:
        groups = {c: R.loc[R["dominant"] == c, v].dropna() for c in ORDER}
        groups = {c: g for c, g in groups.items() if len(g) >= 10}
        if len(groups) < 3:
            continue
        H, _ = kruskal(*groups.values())
        n, k = sum(len(g) for g in groups.values()), len(groups)
        sep.append({"variable": v, "eta2": (H - k + 1) / (n - k), "states": k, "n": n,
                    **{c: f"{g.median():.3g} ({len(g)})" for c, g in groups.items()}})  # fmt: skip
    say("Paired measured vs model in each state's dominant rows (same rows; median measured, median model, median ratio, n):")
    for a, b_ in (("phosphate_umol_l", "m_phosphate"), ("nitrate_umol_l", "m_nitrate"), ("chl_mg_m3", "m_chl"), ("temperature_c", "m_temperature_c")):
        for c in ORDER:
            x = R.loc[R["dominant"] == c, [a, b_, "set"]].dropna()
            if a == "chl_mg_m3":
                x = x[x["set"] != "Bio-GO-SHIP"]
            if len(x) >= 4:
                say(f"   {a:17s} {c} {NAMES[c]:24s} measured {x[a].median():8.3f}  model {x[b_].median():8.3f}  "
                    f"diff {(x[a] - x[b_]).median():+8.3f}  n {len(x)}")
    say()
    sep = pd.DataFrame(sep).sort_values("eta2", ascending=False)
    sep.round(3).to_csv(OUT / "state_separation.csv", index=False)
    say(sep.round(3).to_string(index=False))
    (OUT / "state_profiles.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
