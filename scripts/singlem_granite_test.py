#!/usr/bin/env python3
"""Coverage project R119 step 2: do SingleM targets carry the same Granite skill as the KO-pipeline targets?

Samples: the public Bio-GO-SHIP libraries (data/external/biogoship_public) that have a SingleM profile and are in the
main model's sample set (data/targets/ko_samples.csv). Same tiles, same model for every target set: Granite 32 PCs,
ridge, penalty per target by leave-cruise-out inside the training cruises ("cv"), technical part (platform + read-pair
spline) removed as in main_model.setup, every cruise held out in turn (scripts/main_model.loco).

Target sets (CLR, half-count style pseudocount, features in >= 90% of the samples used):
  ko_current   the paper's genus targets (data/targets/taxa/taxa_genus_clr.csv, KO pipeline cov50; incl. eukaryotes)
  ko_prok      KO-pipeline genus reads, Bacteria + Archaea only (data/targets/taxa/genus_counts.tsv)
  singlem      SingleM genus coverage (genus rows plus their species rows), Bacteria + Archaea
  matched      genera in >= 90% on both sides (GTDB suffixes dropped, as singlem_check.base), CLR over that shared set
               on each side: the like-for-like test (per-genus R2 paired)
States: Hellinger NMF (k = 8, random_state 0) on each source's prokaryote genus shares (genera in >= 50% of samples),
state fractions predicted the same way; pooled explained variance.
Quick checks (R128, options): --rank family / order (KO side from <rank>_counts.tsv and taxa_<rank>_clr.csv);
--source otu: SingleM read counts (num_hits) summed per taxon from the OTU table (each OTU's own taxonomy, so deeper
than the condensed profile; true counts, so the KO-style pseudocount 0.5 / total); --drop-flagged: leave out runs
flagged by scripts/singlem_check.py (coverage or markers far below the median). Each variant writes to OUT/<tag>.
--source kraken2 (R130): Bracken re-estimated read counts per taxon at the rank (cluster/kraken2_profile.sbatch,
GTDB r226), from data/external/biogoship_public/kraken2/<run>/bracken_<rank>.tsv; the "singlem" target columns then
hold the Kraken2 side.
Bar (R119, proposed): median genus R2 and pooled state R2 of SingleM within 0.02 of the KO pipeline, or inside the
spread over held-out cruises. To be confirmed by the user.
Outputs: data/results/singlem_granite/{genus_r2.csv, matched_r2.csv, scores.csv, by_cruise.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/singlem_granite_test.py [--rank genus|family|order]
       [--source profile|otu] [--drop-flagged]
"""

import argparse
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import NMF

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from singlem_check import base  # noqa: E402
from water_mass_test import features  # noqa: E402

SET = REPO / "data" / "external" / "biogoship_public"
TX = REPO / "data" / "targets" / "taxa"
OUT = REPO / "data" / "results" / "singlem_granite"
PROK = ("Bacteria", "Archaea")
BAD = ("uncultured", "unclassified", "environmental")
MODELS = [("granite", "cv")]
MIN_PREV, STATE_PREV, K = 0.9, 0.5, 8
DEPTH = {"order": 4, "family": 5, "genus": 6}  # position in "Root; d__; p__; c__; o__; f__; g__"
A = argparse.Namespace(rank="genus", source="profile", drop_flagged=False)
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def sm_rank(path):
    """Per-taxon SingleM abundance at A.rank, Bacteria + Archaea: profile coverage (rows at or below the rank) or OTU
    read counts (num_hits, each OTU's own taxonomy)."""
    if A.source == "kraken2":  # Bracken re-estimated reads at the rank; the GTDB database holds only prokaryotes
        b = pd.read_csv(path / f"bracken_{A.rank}.tsv", sep="\t")
        return b.groupby(b["name"].str.replace(r"^[a-z]__", "", regex=True))["new_est_reads"].sum()
    if A.source == "otu":
        with gzip.open(path / "otu.tsv.gz", "rt") as f:
            p = pd.read_csv(f, sep="\t", usecols=["num_hits", "taxonomy"]).rename(columns={"num_hits": "v"})
    else:
        p = pd.read_csv(path / "profile.tsv", sep="\t", usecols=["coverage", "taxonomy"]).rename(columns={"coverage": "v"})
    parts = p["taxonomy"].str.split("; ")
    p = p[parts.str[1].str.replace("d__", "", regex=False).isin(PROK) & (parts.str.len() > DEPTH[A.rank])]
    name = p["taxonomy"].str.split("; ").str[DEPTH[A.rank]].str[3:]
    return p["v"].groupby(name).sum()


def singlem_table(keys):
    """SingleM shares per sample_key at A.rank, and the per-sample total (read counts for --source otu)."""
    runs = pd.read_csv(SET / "reads" / "runs.csv", dtype=str).set_index("run_accession")["sample_id"]
    flagged = set()
    if A.drop_flagged:
        chk = pd.read_csv(REPO / "data" / "results" / "singlem_check" / "biogoship_public_runs.csv")
        flagged = set(chk.loc[chk["flags"].notna() & chk["flags"].astype(str).str.strip().ne(""), "run"])
        say(f"Leaving out {len(flagged)} flagged runs: {', '.join(sorted(flagged))}")
    rows, tot = {}, {}
    for d in sorted((SET / ("kraken2" if A.source == "kraken2" else "singlem")).iterdir()):
        if not (d / "done").exists() or d.name not in runs.index or d.name in flagged:
            continue
        lib = runs[d.name]
        if lib in keys.index:
            g = sm_rank(d)
            rows[keys[lib]], tot[keys[lib]] = g / g.sum(), g.sum()
    return pd.DataFrame(rows).T.fillna(0.0), pd.Series(tot)


def ko_table(keys):
    """KO-pipeline genus read shares per sample_key, Bacteria + Archaea, named genera only (as singlem_check.ko_genera)."""
    c = pd.read_csv(TX / f"{A.rank}_counts.tsv", sep="\t", index_col=0)
    c = c.loc[c.index.intersection(keys.index)]
    parts = c.columns.str.split(";")
    g = parts.str[-1].str.strip()
    ok = parts.str[0].isin(PROK) & (g != "") & ~g.str.contains(r"_X+$") & ~g.str.lower().str.startswith(BAD)
    c = c.loc[:, ok]
    c.columns = g[ok]
    c = c.T.groupby(level=0).sum().T
    totals = c.sum(1)
    return c.div(totals, axis=0).groupby(keys[c.index].to_numpy()).mean(), totals.groupby(keys[c.index].to_numpy()).sum()


def clr(shares, pseudo):
    logs = np.log(shares.to_numpy() + pseudo.to_numpy()[:, None])
    return pd.DataFrame(logs - logs.mean(1, keepdims=True), index=shares.index, columns=shares.columns)


def sm_pseudo(sh, tot):
    if A.source in ("otu", "kraken2"):
        return 0.5 / tot.loc[sh.index]  # read counts: half a read, as the KO side
    return sh.where(sh > 0).min(1) / 2  # coverage: half the smallest non-zero share of the sample


def fit(name, table, fs, ks):
    path = OUT / "targets" / f"{name}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    table.round(6).rename_axis("sample_key").to_csv(path)
    mm.TARGETS[name] = path
    d = mm.setup(name, fs, ks)
    pred, _ = mm.loco(d, d["ya"], MODELS)
    y, p = d["ya"], pred[MODELS[0]]
    r2 = 1 - ((y - p) ** 2).sum(0) / ((y - y.mean(0)) ** 2).sum(0)
    by = []
    for c in np.unique(d["cr"]):
        m = d["cr"] == c
        if m.sum() >= 5:
            rc = 1 - ((y[m] - p[m]) ** 2).sum(0) / ((y[m] - y[m].mean(0)) ** 2).sum(0)
            by.append({"target": name, "cruise": c, "tiles": int(m.sum()), "median_r2": float(np.median(rc)),
                       "explained": mm.explained(y[m], p[m])})  # fmt: skip
    return pd.Series(r2, index=d["kos"]), mm.explained(y, p), len(y), by


def states(shares, name):
    keep = shares.columns[(shares > 0).mean() >= STATE_PREV]
    sh = shares[keep].div(shares[keep].sum(1), axis=0)
    w = NMF(K, init="nndsvda", random_state=0, max_iter=2000).fit_transform(np.sqrt(sh.to_numpy()))
    w = w / np.maximum(w.sum(1, keepdims=True), 1e-12)
    say(f"  {name} states: {len(keep)} genera in >= {STATE_PREV:.0%} of samples")
    return pd.DataFrame(w, index=sh.index, columns=[f"s{i + 1}" for i in range(K)])


def main():
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--rank", default="genus", choices=list(DEPTH))
    ap.add_argument("--source", default="profile", choices=["profile", "otu", "kraken2"])
    ap.add_argument("--drop-flagged", action="store_true")
    a = ap.parse_args()
    A.rank, A.source, A.drop_flagged = a.rank, a.source, a.drop_flagged
    tag = "_".join([a.rank, a.source] + (["noflag"] if a.drop_flagged else []))
    if tag != "genus_profile":
        OUT = OUT / tag
    OUT.mkdir(parents=True, exist_ok=True)
    say(f"Variant: rank {a.rank}, SingleM source {a.source}, flagged runs {'dropped' if a.drop_flagged else 'kept'}")
    smp = pd.read_csv(SET / "samples.csv")
    keys = smp.set_index("sample_id")["sample_key"]
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    sm, sm_tot = singlem_table(keys)
    ko, ko_tot = ko_table(keys)
    cur = pd.read_csv(TX / f"taxa_{A.rank}_clr.csv", index_col="sample_key")
    common = sm.index.intersection(ko.index).intersection(ks.index).intersection(cur.index)
    say(f"SingleM profiles {len(sm)}, KO genus samples {len(ko)}, in main-model set and both: {len(common)}")
    say("  by cruise: " + ", ".join(f"{c} {n}" for c, n in ks.loc[common, "cruise"].value_counts().items()))
    ks2 = ks.loc[common]
    sm, ko, ko_tot, cur = sm.loc[common], ko.loc[common], ko_tot.loc[common], cur.loc[common]
    fs = features()

    def prevalent(t):
        return t.columns[(t > 0).mean() >= MIN_PREV]

    t_sm = clr(sm[prevalent(sm)], sm_pseudo(sm, sm_tot))
    t_ko = clr(ko[prevalent(ko)], 0.5 / ko_tot)
    # like-for-like: base names on both sides, genera prevalent on both
    smb, kob = sm.T.groupby(sm.columns.map(base)).sum().T, ko.T.groupby(ko.columns.map(base)).sum().T
    both = prevalent(smb).intersection(prevalent(kob))
    m_sm, m_ko = clr(smb[both], sm_pseudo(smb, sm_tot)), clr(kob[both], 0.5 / ko_tot)
    say(f"Genera in >= {MIN_PREV:.0%}: current {cur.shape[1]}, KO prokaryote {t_ko.shape[1]}, SingleM {t_sm.shape[1]}, "
        f"matched on both {len(both)}")

    scores, per, by_cr = [], {}, []
    for name, tab in [("ko_current", cur), ("ko_prok", t_ko), ("singlem", t_sm), ("matched_ko", m_ko),
                      ("matched_singlem", m_sm)]:
        r2, ex, n, by = fit(name, tab, fs, ks2)
        per[name] = r2
        by_cr += by
        scores.append({"target": name, "kind": "genus CLR", "features": len(r2), "tiles": n, "explained": ex,
                       "median_r2": float(r2.median()), "q25": float(r2.quantile(.25)), "q75": float(r2.quantile(.75))})
        say(f"  {name:16s} {len(r2):4d} genera, {n} tiles: pooled explained {ex:.3f}, median genus R2 {r2.median():.3f} "
            f"(IQR {r2.quantile(.25):.3f}-{r2.quantile(.75):.3f})")
    for name, sh in [("states_ko_prok", ko), ("states_singlem", sm)]:
        st = states(sh, name)
        r2, ex, n, by = fit(name, st, fs, ks2)
        by_cr += by
        scores.append({"target": name, "kind": f"NMF k={K} fractions", "features": K, "tiles": n, "explained": ex,
                       "median_r2": float(r2.median()), "q25": float(r2.quantile(.25)), "q75": float(r2.quantile(.75))})
        say(f"  {name:16s} pooled state explained {ex:.3f}; per-state R2 " + " ".join(f"{v:.2f}" for v in r2))

    mt = pd.DataFrame({"ko": per["matched_ko"], "singlem": per["matched_singlem"]})
    mt["diff"] = mt["singlem"] - mt["ko"]
    say(f"Matched genera ({len(mt)}): median R2 KO {mt['ko'].median():.3f}, SingleM {mt['singlem'].median():.3f}; "
        f"median paired difference {mt['diff'].median():+.3f} (IQR {mt['diff'].quantile(.25):+.3f} to "
        f"{mt['diff'].quantile(.75):+.3f}); SingleM higher for {(mt['diff'] > 0).sum()} of {len(mt)}")
    bc = pd.DataFrame(by_cr)
    piv = bc.pivot(index="cruise", columns="target", values="median_r2")
    say("Median genus / state R2 by held-out cruise:\n" + piv.round(3).to_string())
    pd.DataFrame(scores).round(5).to_csv(OUT / "scores.csv", index=False)
    pd.concat({k: v for k, v in per.items()}, names=["target", "genus"]).rename("r2").round(5).to_csv(OUT / "genus_r2.csv")
    mt.round(5).rename_axis("genus").to_csv(OUT / "matched_r2.csv")
    bc.round(5).to_csv(OUT / "by_cruise.csv", index=False)
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
