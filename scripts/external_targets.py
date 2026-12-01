#!/usr/bin/env python3
"""R90: KO and genus targets for the external sets (EMO BON, JGI, Tara Pacific), built like the Bio-GO-SHIP targets.

Input: the counting outputs from Morrill (cluster/count_reads.sbatch, packed by pack_external_counts.sbatch),
data/external/<set>/ko_pipeline/cov{0,50}/<run>/level_<n>_*_ko_counts.tsv.gz, and the mapping summaries
data/external/<set>/mapping/<run>/summary.tsv (sample_id, read pairs after trimming). Reads were subsampled to at most
20 M pairs per run before mapping (R55), with the same Bio-GO-SHIP reference and counting scripts.

Per run: KO counts summed over taxa (level-1 file). Per sample, as scripts/build_ko_targets.py:
  proportions of all KO counts per run, averaged over the sample's runs; total = summed counts;
  samples kept: samples.csv reason == "kept", depth <= 10 m or missing, total >= 1e5 counts;
  CLR over the 3,933 Bio-GO-SHIP target KOs (data/targets/ko_clr.csv columns), pseudocount 0.5 / total.
Genus composition, as scripts/ko_composition.py: KO reads per genus from the level-6 file (keys as ko_carrier.taxkey),
the 648 Bio-GO-SHIP genera of genus_clr_samples.csv + "other" (assigned to any other genus); log(G + 0.5), CLR.
Done for coverage 50 (the targets) and coverage 0 (for the technical comparison).

Outputs (data/external/targets/): <set>_ko_clr_cov{50,0}.csv, <set>_genus_clr_cov50.csv, <set>_samples.csv
(sample metadata, runs, C = log(eukaryote / prokaryote KO-read share) as R68, read pairs after trimming, KO counts at cov 50 and 0, KO-assigned share of mapped reads,
Bio-GO-SHIP KOs absent), summary.txt
Usage: ~/miniforge3/bin/python3 scripts/external_targets.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
from ko_carrier import taxkey  # noqa: E402

EXT = REPO / "data" / "external"
OUT = EXT / "targets"
SETS = ["emo_bon", "jgi_flinkstrom", "tara_pacific"]
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def ko_counts(path):
    t = pd.read_csv(path, sep="\t", usecols=["ko", "count"])
    return t.assign(ko=t["ko"].str.replace("ko:", "", regex=False)).groupby("ko")["count"].sum()


def domain_shares(path):
    """Eukaryote- and prokaryote-assigned shares of a run's KO counts (level-1 file), as R68's C."""
    t = pd.read_csv(path, sep="\t", usecols=["taxon", "count"])
    d = t.groupby(t["taxon"].str.split(";").str[0])["count"].sum()
    tot = d.sum()
    return pd.Series({"euk": d.get("Eukaryota", 0.0) / tot, "prok": (d.get("Bacteria", 0.0) + d.get("Archaea", 0.0)) / tot})


def genus_reads(path, gi):
    t = pd.read_csv(path, sep="\t", usecols=["taxon", "count"])
    g = taxkey(t["taxon"], 6)
    t = t[g != "unassigned"].assign(g=g[g != "unassigned"])
    s = t.groupby("g")["count"].sum()
    out = pd.Series(0.0, index=list(gi) + ["other"])
    known = s.index.isin(gi)
    out[s.index[known]] = s[known].to_numpy()
    out["other"] = s[~known].sum()
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    kos = pd.read_csv(REPO / "data" / "targets" / "ko_clr.csv", nrows=0).columns.drop("sample_key").tolist()
    genera = pd.read_csv(REPO / "data" / "results" / "ko_composition" / "genus_clr_samples.csv", nrows=0).columns.drop("sample_key").tolist()
    gi = [g for g in genera if g != "other"]
    for st in SETS:
        meta = pd.read_csv(EXT / st / "samples.csv").set_index("sample_id")
        runs = []
        for f in sorted((EXT / st / "mapping").glob("*/summary.tsv")):
            r = pd.read_csv(f, sep="\t").iloc[0]
            runs.append({"run": r["run"], "sample_id": r["sample_id"], "pairs_after_trim": r["pairs_after_trim"],
                         "primary_mapped": r["primary_mapped"], "primary_reads": r["primary_reads"]})  # fmt: skip
        runs = pd.DataFrame(runs).set_index("run")
        C = {t: {} for t in (50, 0)}
        G, DS = {}, {}
        for run in runs.index:
            for t in (50, 0):
                f = EXT / st / "ko_pipeline" / f"cov{t}" / run / "level_1_domain_ko_counts.tsv.gz"
                if f.exists():
                    C[t][run] = ko_counts(f)
                    if t == 50:
                        DS[run] = domain_shares(f)
            f6 = EXT / st / "ko_pipeline" / "cov50" / run / "level_6_genus_ko_counts.tsv.gz"
            if f6.exists():
                G[run] = genus_reads(f6, gi)
        out_s = None
        for t in (50, 0):
            M = pd.DataFrame(C[t]).T.fillna(0.0)
            tot = M.sum(1)
            info = runs.loc[M.index].assign(total=tot)
            info = info.join(meta[["depth_m", "reason"]], on="sample_id")
            keep = (info["reason"] == "kept") & ~(info["depth_m"] > 10) & (info["total"] >= 1e5)
            info = info[keep]
            prop = M.loc[info.index].div(info["total"], axis=0)
            ps = prop.groupby(info["sample_id"]).mean()
            totals = info.groupby("sample_id")["total"].sum()
            P = ps.reindex(columns=kos).fillna(0.0)
            absent = (P == 0).sum(1)
            logs = np.log(P.to_numpy() + (0.5 / totals.reindex(P.index)).to_numpy()[:, None])
            clr = pd.DataFrame(logs - logs.mean(1, keepdims=True), index=P.index, columns=kos)
            clr.round(5).rename_axis("sample_key").to_csv(OUT / f"{st}_ko_clr_cov{t}.csv")
            agg = info.groupby("sample_id").agg(runs=("total", "size"), pairs_after_trim=("pairs_after_trim", "sum"),
                                                 primary_mapped=("primary_mapped", "sum"), primary_reads=("primary_reads", "sum"),
                                                 **{f"ko_counts_cov{t}": ("total", "sum")})  # fmt: skip
            agg[f"kos_absent_cov{t}"] = absent
            agg[f"target_share_cov{t}"] = (ps.reindex(columns=kos).fillna(0).sum(1))  # share of KO counts on the 3,933 KOs
            out_s = agg if out_s is None else out_s.join(agg[[f"ko_counts_cov{t}", f"kos_absent_cov{t}", f"target_share_cov{t}"]], how="left")
            say(f"{st} cov{t}: runs {len(M)}, kept runs {len(info)}, samples {len(clr)}; KO counts per sample median "
                f"{totals.median():,.0f}; target KOs absent per sample median {absent.median():.0f} of {len(kos)}; share of counts on "
                f"target KOs median {agg[f'target_share_cov{t}'].median():.3f}")  # fmt: skip
        Gm = pd.DataFrame(G).T.fillna(0.0)
        info = runs.loc[Gm.index]
        Gs = Gm.groupby(info["sample_id"]).sum().reindex(out_s.index)
        Gc = np.log(Gs.to_numpy() + 0.5)
        pd.DataFrame(Gc - Gc.mean(1, keepdims=True), index=Gs.index, columns=genera).round(5).rename_axis("sample_key").to_csv(
            OUT / f"{st}_genus_clr_cov50.csv")  # fmt: skip
        out_s["genus_assigned_share"] = Gs.sum(1) / out_s["ko_counts_cov50"]
        out_s["genus_other_share"] = Gs["other"] / Gs.sum(1)
        ds = pd.DataFrame(DS).T
        ds = ds.groupby(runs.loc[ds.index, "sample_id"]).mean().reindex(out_s.index)
        out_s["euk_share"], out_s["prok_share"] = ds["euk"], ds["prok"]
        out_s["C"] = np.log(ds["euk"] / ds["prok"])
        out_s["ko_share_of_mapped"] = out_s["ko_counts_cov50"] / out_s["primary_mapped"]
        cols = [c for c in ["section", "lat", "lon", "time_utc", "depth_m", "size_fraction", "habitat", "replicate", "station"] if c in meta]
        out_s = meta[cols].join(out_s, how="inner")
        inst = pd.read_csv(EXT / st / "reads" / "runs.csv").groupby("sample_id")["instrument_model"].first()
        out_s["instrument"] = inst.reindex(out_s.index)
        out_s.rename_axis("sample_key").to_csv(OUT / f"{st}_samples.csv")
        say(f"  genus: assigned share of KO counts median {out_s['genus_assigned_share'].median():.3f}; 'other' share of "
            f"genus reads median {out_s['genus_other_share'].median():.3f}; instruments {out_s['instrument'].value_counts().to_dict()}")  # fmt: skip
        if "size_fraction" in out_s:
            say(f"  size fractions: {out_s['size_fraction'].value_counts().to_dict()}")
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
