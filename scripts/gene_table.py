#!/usr/bin/env python3
"""Supplementary table of every gene's predictability (RESULTS.md R101 addendum part 7), plus the numbers for the
Figure 1 results text: most predictable genes, high-ceiling genes no input predicts, and skill against taxonomic breadth.

Rows: the 3,933 core KOs (abundance on all 1,215 tiles) and the 5,583 patchy KOs with a ceiling (abundance where
present); 212 KOs are in both sets and appear twice, once per set. Skill = R2 / ceiling (ceiling floored at 0.1), the
Figure 1 scale. Winner = the highest of Granite via community states, in-situ temperature and raw satellite; "none"
when all three are below 0.

Inputs: data/results/main_model/fig1_gene_best.csv (figures/fig1_genes.py); ko_temperature.csv;
        ko_composition/nmf/nmf_route_ko.csv; ko_composition/hurdle_composition.csv; ko_domain/ko_domain_reads.csv;
        ko_carrier/ko_breadth.csv (scripts/ko_breadth.py); KEGG ko00001 BRITE and KO list.
Outputs: tables/table_S_gene_predictability.csv; data/results/main_model/gene_text_numbers.txt
Usage:   ~/miniforge3/bin/python3 scripts/gene_table.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "data" / "results"
LOG = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def main():
    best = pd.read_csv(RES / "main_model" / "fig1_gene_best.csv")
    t = pd.read_csv(RES / "main_model" / "ko_temperature.csv")
    t = t[t["learner"].isin(["ridge", "spline"])].pivot(index="ko", columns="feature_set", values="r2_pooled")
    nmf = pd.read_csv(RES / "ko_composition" / "nmf" / "nmf_route_ko.csv", index_col="ko")
    hc = pd.read_csv(RES / "ko_composition" / "hurdle_composition.csv", index_col="ko")
    dom = pd.read_csv(RES / "ko_domain" / "ko_domain_reads.csv", index_col="ko")
    br = pd.read_csv(RES / "ko_carrier" / "ko_breadth.csv", index_col="ko")
    names = pd.read_csv(REPO / "data/reference/kegg_ko_list.tsv", sep="\t", header=None, names=["ko", "name"]).set_index("ko")["name"]
    brite = pd.read_csv(REPO / "data/reference/kegg_brite_ko00001.csv")
    keep_a = brite["A"].isin(["Metabolism", "Genetic Information Processing", "Environmental Information Processing",
                              "Cellular Processes"]) if "A" in brite else slice(None)  # fmt: skip
    b = brite[keep_a]
    cat = b.groupby("ko")["B"].apply(lambda s: "; ".join(sorted(set(s.dropna()))))
    pw = b.groupby("ko")["C"].apply(lambda s: "; ".join(sorted(set(s.dropna().str.replace(r"\s*\[.*\]$", "", regex=True)))))

    rows = []
    for _, r in best.iterrows():
        k, core = r["ko"], r["set"] == "core"
        ceil = nmf["ceiling"].get(k) if core else hc["abund_ceiling"].get(k)
        if pd.isna(ceil):
            continue
        rows.append({
            "ko": k, "gene_set": r["set"], "gene": r["gene"], "name": names.get(k, ""),
            "kegg_category": cat.get(k, ""), "kegg_pathways": pw.get(k, ""),
            "read_domain": nmf["domain"].get(k) if core else hc["domain"].get(k),
            "eukaryotic_read_share": dom["euk_read_share"].get(k),
            "top_genus": br["top_genus"].get(k), "top_genus_share": br["top_share"].get(k),
            "effective_genera": br["n_genera_eff"].get(k),
            "prevalence_tiles": 1.0 if core else hc["prevalence"].get(k),
            "r2_granite_route": r["route"], "r2_granite_direct": r["direct"], "r2_temperature": r["temp"],
            "r2_raw_satellite": r["sat"], "r2_time_place": t["metadata"].get(k) if core else np.nan,
            "ceiling": ceil,
        })
    g = pd.DataFrame(rows)
    c = g["ceiling"].clip(lower=0.1)
    for a, s in (("granite", "r2_granite_route"), ("temperature", "r2_temperature"), ("raw_satellite", "r2_raw_satellite")):
        g[f"skill_{a}"] = g[s] / c
    sk = g[["skill_granite", "skill_temperature", "skill_raw_satellite"]]
    g["best_skill"] = sk.max(axis=1)
    g["highest_input"] = np.where(g["best_skill"] < 0, "none",
                                  sk.idxmax(axis=1).str.replace("skill_", "").str.replace("granite", "Granite"))
    g = g.sort_values(["gene_set", "skill_granite"], ascending=[True, False])
    out = REPO / "tables" / "table_S_gene_predictability.csv"
    out.parent.mkdir(exist_ok=True)
    g.round(4).to_csv(out, index=False)
    say(f"table: {len(g):,} rows ({(g['gene_set'] == 'core').sum():,} core, {(g['gene_set'] == 'patchy').sum():,} patchy) -> {out.relative_to(REPO)}")
    analyse(g)
    (RES / "main_model" / "gene_text_numbers.txt").write_text("\n".join(LOG) + "\n")


def analyse(g):
    pd.set_option("display.width", 250, "display.max_colwidth", 48)
    cols = ["ko", "gene", "name", "read_domain", "top_genus", "top_genus_share", "r2_granite_route", "ceiling",
            "skill_granite", "r2_temperature", "r2_raw_satellite"]  # fmt: skip
    core = g[g["gene_set"] == "core"].set_index("ko", drop=False)
    say("\n== Most predictable core genes by Granite skill (R2 / ceiling), top 30")
    say(core.sort_values("skill_granite", ascending=False)[cols].head(30).round(2).to_string(index=False))
    say("\n== Most predictable core genes by raw Granite R2, top 20")
    say(core.sort_values("r2_granite_route", ascending=False)[cols].head(20).round(2).to_string(index=False))
    pat = g[g["gene_set"] == "patchy"].set_index("ko", drop=False)
    say("\n== Most predictable patchy genes (abundance where present) by Granite skill, top 20 (prevalence shown)")
    say(pat.sort_values("skill_granite", ascending=False)[cols + ["prevalence_tiles"]].head(20).round(2).to_string(index=False))

    say("\n== High-ceiling core genes no input predicts (ceiling >= 0.5, best skill < 0.05), by ceiling")
    hc = core[(core["ceiling"] >= 0.5) & (core["best_skill"] < 0.05)]
    say(f"n = {len(hc)} of {(core['ceiling'] >= 0.5).sum()} core genes with ceiling >= 0.5")
    say(hc.sort_values("ceiling", ascending=False)[cols].head(30).round(2).to_string(index=False))

    marker = {"K02040": "pstS", "K02036": "pstB", "K01077": "phoA", "K07093": "phoX", "K02044": "phnD", "K06163": "phnJ",
              "K02588": "nifH", "K10944": "amoA", "K01428": "ureC", "K11959": "urtA", "K00367": "narB", "K00366": "nirA",
              "K02639": "petF", "K02703": "psbA", "K01601": "rbcL", "K04043": "dnaK", "K04077": "groEL",
              "K03704": "cspA", "K02014": "TC.FEV.OM", "K02217": "ftnA", "K00376": "nosZ", "K00368": "nirK",
              "K08906": "petJ", "K02108": "atpB", "K02639 ": "", "K04564": "SOD2", "K03781": "katE", "K08928": "pufL",
              "K13993": "HSP20", "K03406": "mcp", "K02406": "fliC", "K08738": "cytC", "K02110": "atpE",
              "K08926": "pufA"}  # fmt: skip
    say("\n== Selected environmentally responsive marker genes (core and patchy)")
    m = g[g["ko"].isin(marker)].copy()
    say(m[["ko", "gene_set", "gene", "read_domain", "top_genus", "prevalence_tiles", "ceiling", "skill_granite",
           "skill_temperature", "skill_raw_satellite", "highest_input"]].round(2).to_string(index=False))  # fmt: skip

    say("\n== Skill against taxonomic breadth (effective number of carrier genera)")
    for st, d in (("core", core), ("patchy", pat)):
        d = d.dropna(subset=["effective_genera"])
        rho, p = spearmanr(np.log(d["effective_genera"]), d["skill_granite"])
        say(f"{st}: n {len(d):,}; Spearman rho(log effective genera, Granite skill) {rho:+.3f} (p {p:.1e})")
        rho, p = spearmanr(d["top_genus_share"], d["skill_granite"])
        say(f"{st}: Spearman rho(top-genus share, Granite skill) {rho:+.3f} (p {p:.1e})")
        q = pd.qcut(d["effective_genera"], 4, labels=["narrowest", "2nd", "3rd", "widest"])
        tab = d.groupby(q, observed=True).agg(n=("ko", "size"), genera_range=("effective_genera", lambda x: f"{x.min():.1f}-{x.max():.1f}"),
                                               median_skill=("skill_granite", "median"),
                                               iqr_lo=("skill_granite", lambda x: x.quantile(0.25)),
                                               iqr_hi=("skill_granite", lambda x: x.quantile(0.75)))  # fmt: skip
        say(tab.round(3).to_string())
        for dm in ("prokaryotic", "mixed", "eukaryotic"):
            e = d[d["read_domain"] == dm]
            if len(e) > 30:
                rho, p = spearmanr(np.log(e["effective_genera"]), e["skill_granite"])
                qq = e.groupby(pd.qcut(e["effective_genera"], 4, labels=False), observed=True)["skill_granite"].median()
                say(f"  {st} {dm}: n {len(e):,}; rho {rho:+.3f} (p {p:.1e}); quartile medians narrow->wide "
                    + " / ".join(f"{v:.3f}" for v in qq))
        # narrow genes: which genera
        nar = d[d["effective_genera"] <= d["effective_genera"].quantile(0.25)]
        say(f"  {st} narrowest quartile: top genera " + "; ".join(f"{k} {v}" for k, v in nar["top_genus"].value_counts().head(8).items()))
        say("  median skill by top genus within the narrowest quartile (genera with >= 15 KOs): " + "; ".join(
            f"{k} {v:.2f} (n {n})" for k, (v, n) in nar.groupby("top_genus")["skill_granite"].agg(["median", "size"])
            .query("size >= 15").sort_values("median", ascending=False).iterrows()))  # fmt: skip


if __name__ == "__main__":
    main()
