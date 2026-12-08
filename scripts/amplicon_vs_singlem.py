#!/usr/bin/env python3
"""R124: 16S amplicon genera vs SingleM genera on the same Bio-GO-SHIP water (harmonization test bed, R122/R123).

Pairs: data/external/biogoship_16s/samples.csv (16S run -> metagenome run) where the 16S run is in the amplicon table
(cluster/amplicon_16s.sbatch) and the metagenome run has a SingleM profile (biogoship_public). Both sides prokaryote
genera only, renormalised to their genus-assigned reads (16S: GTDB SINTAX >= 0.8, organelles removed; SingleM: genus and
species rows). The KO-pipeline genus reads of the same library are a third view where the stash has them.

Per sample (as scripts/singlem_check.agreement): each side's share in matched genera, Spearman of log shares over genera
on both sides, Bray-Curtis on matched genera. Per genus (genera on both sides in >= 50% of pairs): mean share each side
(ratio = how much 16S over- or under-counts, e.g. rRNA copy number), and Spearman across samples of the two sides'
shares: whether a genus rises and falls together, which is what a model trained on one and applied to the other needs.
Outputs: data/results/amplicon_vs_singlem/{pairs.csv, genera.csv, summary.txt}
Usage: ~/miniforge3/bin/python3 scripts/amplicon_vs_singlem.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts")]
from singlem_check import STASH, agreement, base, ko_genera, singlem_genera  # noqa: E402

EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "amplicon_vs_singlem"


def main():
    s = pd.read_csv(EXT / "biogoship_16s" / "samples.csv")
    amp = pd.read_csv(EXT / "biogoship_16s" / "amplicon" / "genus_shares.csv.gz", index_col=0)
    pub = pd.read_csv(EXT / "biogoship_public" / "reads" / "runs.csv").drop_duplicates("run_accession").set_index("run_accession")
    sm_dir = EXT / "biogoship_public" / "singlem"
    s = s[s["run_accession"].isin(amp.index) & s["metagenome_run"].map(lambda r: (sm_dir / str(r) / "done").exists())]
    rows, A, S, K = [], {}, {}, {}
    for _, r in s.iterrows():
        a = amp.loc[r["run_accession"]].drop("unassigned", errors="ignore")
        a = a[a > 0]
        a = a.groupby(a.index.map(base)).sum()
        sm, _ = singlem_genera(sm_dir / r["metagenome_run"] / "profile.tsv")
        sm = sm.groupby(sm.index.map(base)).sum()
        row = {"sample_id": r["sample_id"], "run_16s": r["run_accession"], "run_mg": r["metagenome_run"], "section": r["section"],
               "amp_unassigned": amp.loc[r["run_accession"]].get("unassigned", np.nan)}  # fmt: skip
        row.update({f"{k}_16s_vs_sm": v for k, v in agreement(a, sm).items()})
        lib = pub.loc[r["metagenome_run"], "sample_id"]
        ko = STASH / str(lib) / "level_6_genus_ko_counts.tsv.gz"
        if ko.exists():
            k = ko_genera(ko)
            k = k.groupby(k.index.map(base)).sum()
            row.update({f"{kk}_16s_vs_ko": v for kk, v in agreement(a, k).items()})
            row.update({f"{kk}_sm_vs_ko": v for kk, v in agreement(sm, k).items()})
            K[r["sample_id"]] = k / k.sum()
        rows.append(row)
        A[r["sample_id"]], S[r["sample_id"]] = a / a.sum(), sm / sm.sum()
    P = pd.DataFrame(rows)
    A, S = pd.DataFrame(A).T.fillna(0), pd.DataFrame(S).T.fillna(0)
    both = A.columns.intersection(S.columns)
    common = [g for g in both if ((A[g] > 0) & (S[g] > 0)).mean() >= 0.5]
    G = []
    for g in common:
        ok = (A[g] > 0) & (S[g] > 0)
        G.append({"genus": g, "pairs_both": int(ok.sum()), "mean_16s": A[g].mean(), "mean_sm": S[g].mean(),
                  "ratio_16s_over_sm": A[g].mean() / S[g].mean(),
                  "spearman_across_samples": spearmanr(A.loc[ok, g], S.loc[ok, g])[0]})  # fmt: skip
    G = pd.DataFrame(G).sort_values("mean_sm", ascending=False)
    OUT.mkdir(parents=True, exist_ok=True)
    P.to_csv(OUT / "pairs.csv", index=False)
    G.to_csv(OUT / "genera.csv", index=False)

    q = lambda v, f="{:.2f}": f"{f.format(v.median())} ({f.format(v.quantile(.1))}-{f.format(v.quantile(.9))})"  # noqa: E731
    L = [f"{len(P)} samples with a 16S amplicon run and a SingleM-profiled metagenome "
         f"({', '.join(f'{k} {v}' for k, v in P['section'].value_counts().items())}); KO genus reads for {P['spearman_log_16s_vs_ko'].notna().sum() if 'spearman_log_16s_vs_ko' in P else 0}",
         "per sample, median (10-90%):   16S vs SingleM | 16S vs KO | SingleM vs KO"]  # fmt: skip
    for m, lab in [("sm_share_matched", "first side's share in matched genera"), ("ko_share_matched", "second side's share in matched genera"),
                   ("genera_matched", "genera matched"), ("spearman_log", "Spearman of log shares"), ("bray_curtis", "Bray-Curtis (matched genera)")]:  # fmt: skip
        vals = [q(P[f"{m}_{c}"].dropna()) if f"{m}_{c}" in P and P[f"{m}_{c}"].notna().any() else "n/a" for c in ("16s_vs_sm", "16s_vs_ko", "sm_vs_ko")]
        L.append(f"  {lab:<38} " + " | ".join(vals))
    L.append(f"16S prokaryote reads without a GTDB genus (>= 0.8): {q(P['amp_unassigned'])}")
    L.append(f"per genus ({len(G)} genera on both sides in >= 50% of pairs): Spearman across samples median "
             f"{G['spearman_across_samples'].median():.2f} (10-90% {G['spearman_across_samples'].quantile(.1):.2f}-"
             f"{G['spearman_across_samples'].quantile(.9):.2f}); 16S/SingleM mean-share ratio median {G['ratio_16s_over_sm'].median():.2f} "
             f"(10-90% {G['ratio_16s_over_sm'].quantile(.1):.2f}-{G['ratio_16s_over_sm'].quantile(.9):.2f})")  # fmt: skip
    L.append("top genera by SingleM share:\n" + G.head(15).round(3).to_string(index=False))
    for g in ("Vibrio", "Pelagilacustribacter", "Pelagibacter", "Prochlorococcus"):
        if g in A or g in S:
            L.append(f"{g}: 16S mean {A[g].mean() if g in A else 0:.3f} (in {(A[g] > 0).mean() if g in A else 0:.2f} of samples); "
                     f"SingleM mean {S[g].mean() if g in S else 0:.4f} (in {(S[g] > 0).mean() if g in S else 0:.2f})")  # fmt: skip
    txt = "\n".join(L)
    (OUT / "summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
