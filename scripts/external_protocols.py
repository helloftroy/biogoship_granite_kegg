#!/usr/bin/env python3
"""R97: sampling, filtration, extraction, library and sequencing metadata for every sample of Bio-GO-SHIP and the
external sets, to find candidate technical causes of the set-wide offsets (R90, R91, R95, R96).

Sources (per sample where the archive records it, otherwise per dataset from the methods papers):
  Bio-GO-SHIP  FAIRe workbook (sampleMetadata: samp_size, samp_store_sol, nucl_acid_ext_kit, filter_name;
               experimentRunMetadata: instrument, seq_run_id) joined to the KO-target samples; dataset methods from
               Larkin et al. 2021 Sci Data 8:107 (PMC8052323) for the cruises it covers (lysis-buffer Sterivex,
               Bostrom extraction, Nextera tagmentation with 13 PCR cycles). The FAIRe sheet records Zymo MagBead
               extraction / dry Sterivex for the newer cruises; their library kit is not recorded.
  EMO BON      EMO BON logsheets (data/external/emo_bon/source/logsheets/*_water_sampling.csv: volume, time to
               filtration, size fraction, storage, sequencing batch) and ENA sample attributes (DNA concentration,
               PCR conditions, library SOP, extraction protocol)
  Tara Pacific ENA sample attributes (environment code, device, protocol label); methods from Lombard et al. 2023
               (PMC10235096: 20 um sieve, 50 L carboys, sequential 3 um polycarbonate and 0.22 um PES, S023 = 0.2-3
               um; 100 L for SRF, 50 L for CSW) and Belser et al. 2023 (PMC10235121: cryogrinding, NucleoSpin RNA +
               DNA buffer (Macherey-Nagel), NEBNext Ultra II ligation library, Genoscope)
  JGI          Monterey Bay: Nowinski et al. 2019 Sci Data (PMC6646334): ESP autonomous sampler (RNAlater) or Niskin
               grab (flash frozen), <= 1 L, 5.0 um PVDF stacked on 0.22 um PVDF, metagenome from the 0.22 um filter
               (0.22-5 um), ZymoBIOMICS DNA/RNA Miniprep with internal DNA standards (0.5-5 % of reads), JGI library,
               HiSeq 2500 2 x 151. Other JGI sites: not recorded.
  all external read length and depth from our mapping summaries (bases / pairs in), instrument from ENA runs.

Outputs: data/external/protocols/{sample_protocols.csv, dataset_protocols.csv, biogoship_cruise_protocols.csv,\n         ena_sample_attributes.csv (cache)}
Usage: ~/miniforge3/bin/python3 scripts/external_protocols.py
"""

import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
from biogoship.tables import REPO_ROOT  # noqa: E402

EXT = REPO / "data" / "external"
OUT = EXT / "protocols"
ENA_KEYS = {"size-fraction lower threshold": "frac_low_um", "size-fraction upper threshold": "frac_up_um", "amount or size of sample collected": "volume_ena",
            "dna concentration": "dna_conc_ng_ul", "pcr conditions": "pcr_conditions", "relevant standard operating procedures": "library_sop",
            "nucleic acid extraction": "extraction_ref", "sequence_batch_rundate": "seq_batch_rundate", "sample material processing": "sample_processing",
            "sampling event, environment": "tara_env", "sampling event, device label": "tara_device", "sample protocol, label": "tara_protocol",
            "environmental material label": "tara_material"}  # fmt: skip


def ena_attributes(accs):
    cache = OUT / "ena_sample_attributes.csv"
    have = pd.read_csv(cache, index_col="sample_accession") if cache.exists() else pd.DataFrame()
    todo = [a for a in accs if a not in have.index]
    rows = []
    for i in range(0, len(todo), 40):
        chunk = ",".join(todo[i:i + 40])
        xml = subprocess.run(["curl", "-s", f"https://www.ebi.ac.uk/ena/browser/api/xml/{chunk}"], capture_output=True, text=True, check=True).stdout
        for s in ET.fromstring(xml).iter("SAMPLE"):
            r = {"sample_accession": s.get("accession")}
            for a in s.iter("SAMPLE_ATTRIBUTE"):
                k = a.findtext("TAG")
                if k in ENA_KEYS:
                    r[ENA_KEYS[k]] = (a.findtext("VALUE") or "") + (" " + a.findtext("UNITS") if a.findtext("UNITS") else "")
            rows.append(r)
        print(f"  ENA samples {min(i + 40, len(todo))} / {len(todo)}", flush=True)
    if rows:
        have = pd.concat([have, pd.DataFrame(rows).set_index("sample_accession")])
        have.to_csv(cache)
    return have


def read_stats(st):
    out = []
    for f in (EXT / st / "mapping").glob("*/summary.tsv"):
        r = pd.read_csv(f, sep="\t").iloc[0]
        out.append({"sample_id": r["sample_id"], "pairs_in": r["pairs_in"], "pairs_after_trim": r["pairs_after_trim"]})
    return pd.DataFrame(out).groupby("sample_id").agg(pairs_in=("pairs_in", "sum"), pairs_after_trim=("pairs_after_trim", "sum"))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    frames = []
    # ---- external sets
    for st, lab in [("emo_bon", "EMO BON"), ("tara_pacific", "Tara Pacific"), ("jgi_flinkstrom", "JGI")]:
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        runs = pd.read_csv(EXT / st / "reads" / "runs.csv")
        first = runs.groupby("sample_id").first()
        d = pd.DataFrame(index=smp.index)
        d["dataset"] = lab
        d["section"] = smp["section"]
        d["instrument"] = first["instrument_model"].reindex(d.index).str.replace("Illumina ", "")
        rl = runs["base_count"] / runs["read_count"]  # ENA: per read (Genoscope submissions count both mates) or per pair (JGI)
        runs["read_length"] = np.where(rl > 200, rl / 2, rl)
        d["read_length"] = runs.groupby("sample_id")["read_length"].mean().reindex(d.index)
        d = d.join(read_stats(st))
        d["ko_counts_cov50"] = smp["ko_counts_cov50"]
        if st in ("emo_bon", "tara_pacific"):
            att = ena_attributes(first["sample_accession"].reindex(d.index).dropna().unique().tolist())
            a = att.reindex(first["sample_accession"].reindex(d.index)).set_axis(d.index)
            d = d.join(a)
        if st == "emo_bon":
            ls = pd.concat([pd.read_csv(f) for f in sorted((EXT / st / "source" / "logsheets").glob("*_water_sampling.csv"))])
            ls = ls.drop_duplicates("source_mat_id").set_index("source_mat_id")
            d["volume_L"] = pd.to_numeric(ls["samp_size_vol"].reindex(d.index), errors="coerce")
            d["time_to_filtration_h"] = pd.to_numeric(ls["time_fi"].reindex(d.index), errors="coerce")
            d["size_fraction"] = smp["size_fraction"]
            d["collection"] = ls["samp_collect_device"].reindex(d.index)
            d["storage"] = "frozen " + ls["samp_store_temp"].reindex(d.index).astype(str) + " C"
            d["seq_batch"] = ls["seq_batch"].reindex(d.index)
            d["filter"] = np.where(d["size_fraction"] == "3-200", "200 um mesh? + 3 um membrane (3-200 um)", "0.2 um membrane after 3 um (0.2-3 um)")
            d["extraction"] = "cryogrinding + Macherey-Nagel NucleoSpin (EMO BON / Genoscope SOP)"
            d["library"] = "NEBNext Ultra II ligation (" + d["library_sop"].fillna("").str.split(";").str[0] + "), " + \
                d["pcr_conditions"].fillna("").str.extract(r"Nocycles:(\d+)")[0].fillna("?") + " PCR cycles"  # fmt: skip
            d["center"] = "Genoscope"
        elif st == "tara_pacific":
            env = d["tara_env"].fillna("").str.split().str[0]
            d["size_fraction"] = "0.2-3"
            d["volume_L"] = np.where(env.str.endswith("SRF"), 100.0, np.where(env == "C-CSW", 50.0, np.nan))
            d["collection"] = d["tara_device"].fillna("") + " (" + env + ")"
            d["filter"] = "20 um sieve, 3 um polycarbonate, then 0.22 um PES (0.2-3 um)"
            d["storage"] = "liquid nitrogen"
            d["extraction"] = "cryogrinding + Macherey-Nagel NucleoSpin RNA + DNA buffer"
            d["library"] = "NEBNext Ultra II ligation (sonication), PCR"
            d["center"] = "Genoscope"
        else:
            mb = (d["section"] == "JGI_MontereyBay").to_numpy()
            d["size_fraction"] = np.where(mb, "0.22-5", "not recorded")
            d["volume_L"] = np.where(mb, 1.0, np.nan)
            d["collection"] = np.where(mb, "ESP autonomous sampler or Niskin grab, M0 mooring, 5-7 m", "not recorded")
            d["filter"] = np.where(mb, "5.0 um PVDF stacked on 0.22 um PVDF; metagenome from 0.22 um filter", "not recorded")
            d["storage"] = np.where(mb, "RNAlater (ESP) or flash frozen (grab)", "not recorded")
            d["extraction"] = np.where(mb, "ZymoBIOMICS DNA/RNA Miniprep + internal DNA standards", "not recorded")
            d["library"] = "JGI standard (Regular DNA)"
            d["center"] = "DOE JGI"
        frames.append(d)

    # ---- Bio-GO-SHIP
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv", index_col="sample_key")
    wb = REPO_ROOT / "FAIRe-NOAA_uci-ess-biogoship.xlsx"
    sm = pd.read_excel(wb, sheet_name="sampleMetadata", header=2).drop_duplicates("samp_name").set_index("samp_name")
    er = pd.read_excel(wb, sheet_name="experimentRunMetadata", header=2)
    er = er[er["lib_id"].astype(str).str.contains("MetaG|metaG|_meta|SRR", regex=True) | er["seq_run_id"].astype(str).str.contains("MetaG")]
    er1 = er.drop_duplicates("samp_name").set_index("samp_name")
    b = pd.DataFrame(index=ks.index)
    b["dataset"] = "Bio-GO-SHIP"
    b["section"] = ks["cruise"]
    b["instrument"] = ks["instrument"].map({"OBI_2131": "HiSeq 4000", "OBI_2631": "NovaSeq 6000", "OBI_3310": "NovaSeq X"})
    b["ko_counts_cov50"] = ks["total"]
    m = sm.reindex(b.index)
    vol = pd.to_numeric(m["samp_size"], errors="coerce")
    b["volume_L"] = np.where((m["samp_size_unit"].astype(str).str.lower() == "ml") | (vol > 100), vol / 1000, vol)  # '8000 L' = mL
    b["collection"] = m["collection_method"]
    b["storage"] = m["samp_store_sol"].astype(str).replace({"nan": "not recorded"})
    kit = m["nucl_acid_ext_kit"].astype(str)
    # Larkin et al. 2021 covers the public PRJNA656268 cruises; the FAIRe sheet records nothing for them
    larkin = b["section"].isin(["AE1319-2013", "AMT28-2018", "BVAL46-2011", "C13.5/A13.5-2020", "I07N-2018", "I09N-2016", "NH1418-2014", "P18-2016"])
    b["era"] = np.where(larkin, "Larkin 2021 protocol", "newer cruises")
    b["storage"] = np.where(larkin, "lysis buffer (Larkin 2021), -20 C", b["storage"])
    b["volume_L"] = np.where(larkin & b["volume_L"].isna(), np.nan, b["volume_L"])  # 2-10 L per Larkin 2021, per-sample not recorded
    b["extraction"] = np.where(larkin, "lysozyme / proteinase K / SDS (Bostrom 2004) + Zymo clean-up (Larkin 2021)",
                               np.where(kit.str.contains("Zymo"), kit, "not recorded"))  # fmt: skip
    b["size_fraction"] = ">0.22 (whole water, no prefilter)"
    b["filter"] = "Sterivex 0.22 um PES"
    b["library"] = np.where(larkin, "Nextera tagmentation (reduced volume, Baym 2015), 13 PCR cycles (Larkin 2021)", "not recorded")
    b["center"] = "UC Irvine / UC Davis"
    b["seq_run_id"] = er1["seq_run_id"].reindex(b.index)
    b["read_length"] = 150.0
    frames.append(b)
    A = pd.concat(frames)
    A.index.name = "sample_key"
    A.to_csv(OUT / "sample_protocols.csv")

    # summary per dataset (section for JGI)
    def summ(g):
        f = lambda c: "; ".join(f"{k} ({v})" for k, v in g[c].fillna("not recorded").astype(str).value_counts().head(4).items())  # noqa: E731
        return pd.Series({"samples": len(g), "instrument": f("instrument"), "read_length_median": g["read_length"].median(),
                          "pairs_in_median_M": g["pairs_in"].median() / 1e6 if "pairs_in" in g else np.nan,
                          "ko_counts_median_M": g["ko_counts_cov50"].median() / 1e6, "size_fraction": f("size_fraction"),
                          "volume_L": f("volume_L"), "collection": f("collection"), "storage": f("storage"), "extraction": f("extraction"),
                          "library": f("library")})  # fmt: skip

    key = A["dataset"].where(A["dataset"] != "JGI", "JGI " + A["section"].str.replace("JGI_", ""))
    S = A.groupby(key).apply(summ)
    S.to_csv(OUT / "dataset_protocols.csv")
    bg = A[A["dataset"] == "Bio-GO-SHIP"]
    C = bg.groupby("section").agg(samples=("instrument", "size"), era=("era", "first"), instrument=("instrument", lambda v: "/".join(sorted(v.dropna().unique()))),
                                  storage=("storage", lambda v: "/".join(sorted(v.unique()))), extraction=("extraction", lambda v: "/".join(sorted(v.unique()))),
                                  volume_L_median=("volume_L", "median"), ko_counts_median_M=("ko_counts_cov50", lambda v: v.median() / 1e6))  # fmt: skip
    C.to_csv(OUT / "biogoship_cruise_protocols.csv")
    print(C.round(2).to_string())
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 120)
    for ds, r in S.iterrows():
        print(f"\n== {ds}")
        for c, v in r.items():
            print(f"   {c}: {v}")
    if "dna_conc_ng_ul" in A:
        e = A[A["dataset"] == "EMO BON"]
        print("\nEMO BON per sample: volume", e["volume_L"].describe().round(2).to_dict(), "| time to filtration h", e["time_to_filtration_h"].describe().round(2).to_dict())
        print("  seq batches", e["seq_batch"].value_counts().to_dict(), "| run dates", e["seq_batch_rundate"].value_counts().to_dict())
        print("  PCR", e["pcr_conditions"].value_counts().to_dict())
    t = A[A["dataset"] == "Tara Pacific"]
    print("\nTara: env", t["tara_env"].value_counts().to_dict(), "| device", t["tara_device"].value_counts().to_dict(), "| protocol", t["tara_protocol"].value_counts().to_dict())
    print(pd.crosstab(t["tara_env"], t["instrument"]))


if __name__ == "__main__":
    main()
