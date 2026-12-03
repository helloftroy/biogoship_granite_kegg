#!/usr/bin/env python3
"""In-situ (and provider-supplied) physical / chemical metadata for the external sample sets, one row per sample key.

Sources:
  Tara Pacific  Lombard et al. 2023 environmental context, version 2 (Zenodo 10.5281/zenodo.6299409), the "mean"
                file, downloaded to data/external/tara_pacific/source/env_context/. Our sample keys (TARA_<biosample>)
                are matched to its sample ids through the ENA sample alias (ena_runs_PRJEB64422.tsv); all 81 match.
                Columns used (first non-missing in each list):
                  temperature  underway TSG 2 m, handheld CTD 2 m
                  salinity     underway TSG 2 m, handheld CTD 2 m
                  nitrate      discrete surface samples (mmol m-3 = umol/L)
                  phosphate    discrete surface samples
                  chlorophyll  underway ACS 2 m, satellite 1/24 degree
                  MLD          Copernicus CMEMS model (provider-extracted)
  EMO BON       the observatories' "measured" logsheets (data/external/emo_bon/source/logsheets/*_water_measured.csv),
                matched on source_mat_id = sample key (all 122 match): sea_surf_temp, sea_surf_salinity, chlorophyll,
                nitrate, phosphate.
  JGI           no measured metadata in hand (no biosample links); see cluster/model_fields_external.sbatch for the
                GLORYS / PISCES values used for all three sets.

Output (gitignored, rebuild with this script): data/external/targets/external_env_insitu.csv
Usage: ~/miniforge3/bin/python3 scripts/external_env.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
EXT = REPO / "data" / "external"
TARA = {"temperature_c": ["temperature_2m-below-sea-surface_observed-with_underway-tsg_degree-celsius",
                          "temperature_2m-below-sea-surface_observed-with_handheld-ctd_degree-celsius"],
        "salinity": ["salinity_2m-below-sea-surface_observed-with_underway-tsg_practical-salinity-unit",
                     "salinity_2m-below-sea-surface_observed-with_handheld-ctd_practical-salinity-unit"],
        "nitrate_umol_l": ["nitrate-concentration_at-sea-surface_observed-with_discrete-nutrient-samples_millimole-per-cubic-metre"],
        "phosphate_umol_l": ["phosphate-concentration_at-sea-surface_observed-with_discrete-nutrient-samples_millimole-per-cubic-metre"],
        "chl_mg_m3": ["chlorophyll-concentration_2m-below-sea-surface_observed-with_underway-acs_milligramme-chla-per-cubic-metre",
                      "chlorophyll-concentration_at-sea-surface_observed-remotely-by_satellite-1/24-degree_milligramme-chla-per-cubic-metre"],
        "mld_m": ["mixed-layer-depth_of-surface-waters_modelled-by_copernicus-cmems_metre"]}  # fmt: skip
EMO = {"temperature_c": "sea_surf_temp", "salinity": "sea_surf_salinity", "chl_mg_m3": "chlorophyll",
       "nitrate_umol_l": "nitrate", "phosphate_umol_l": "phosphate"}  # fmt: skip


def tara():
    raw = pd.read_csv(EXT / "tara_pacific" / "source" / "env_context" / "TARA-PACIFIC_samples-environmental-context_mean_20220131d.tsv",
                      sep="\t", header=None, low_memory=False, dtype=str)  # fmt: skip
    cols = [str(c).removeprefix("mean_") for c in raw.iloc[7]]
    m = raw.iloc[8:].set_axis(cols, axis=1)
    m = m.set_index(cols[0])
    runs = pd.read_csv(EXT / "tara_pacific" / "source" / "ena_runs_PRJEB64422.tsv", sep="\t")
    alias = runs.drop_duplicates("sample_accession").set_index("sample_accession")["sample_alias"]
    s = pd.read_csv(EXT / "targets" / "tara_pacific_samples.csv")
    ids = s["sample_key"].str.replace("TARA_", "", regex=False).map(alias)
    out = pd.DataFrame({"sample_key": s["sample_key"], "set": "Tara Pacific"})
    for k, srcs in TARA.items():
        v = pd.Series(np.nan, index=s.index)
        for c in srcs:
            x = pd.to_numeric(m[c].reindex(ids).to_numpy(), errors="coerce")
            v = v.fillna(pd.Series(x, index=s.index))
        out[k] = v.to_numpy()
    return out


def emo():
    d = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((EXT / "emo_bon" / "source" / "logsheets").glob("*_water_measured.csv"))])
    d = d.drop_duplicates("source_mat_id").set_index("source_mat_id")
    s = pd.read_csv(EXT / "targets" / "emo_bon_samples.csv")
    out = pd.DataFrame({"sample_key": s["sample_key"], "set": "EMO BON"})
    for k, c in EMO.items():
        out[k] = pd.to_numeric(d[c].reindex(s["sample_key"]).to_numpy(), errors="coerce")
    return out


def main():
    T = pd.concat([tara(), emo()], ignore_index=True)
    T.to_csv(EXT / "targets" / "external_env_insitu.csv", index=False)
    print(T.groupby("set").agg(["count", "median"]).round(3).T.to_string())


if __name__ == "__main__":
    main()
