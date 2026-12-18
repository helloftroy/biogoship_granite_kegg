#!/usr/bin/env python3
"""Core KOs the taxonomy oracle (Fig 2a: genus composition x gene content) explains poorly, relative to the ceiling.
RESULTS.md, R85 addendum part 4."""
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
a = pd.read_csv(REPO / "data/results/ko_composition/ko_composition_all.csv", index_col="ko")
a = a[a["set"] == "core"]
t = pd.read_csv(REPO / "tables/table_S_gene_predictability.csv")
c = t[t.gene_set == "core"].set_index("ko")
c["oracle"] = a["abund_r2_oracle"]
c["genus_coverage"] = a["genus_coverage"]
c["frac"] = c.oracle / c.ceiling.clip(lower=0.1)
hi = c.ceiling >= 0.3
c["poor"] = hi & (c.frac < 0.25)
print(f"core {len(c)}; ceiling >= 0.3: {hi.sum()}; oracle < 25% of ceiling: {c.poor.sum()} ({c.poor.sum() / hi.sum() * 100:.1f}%); "
      f"< 50%: {(hi & (c.frac < 0.5)).sum()}; oracle R2 < 0: {(hi & (c.oracle < 0)).sum()}")
p = c[c.poor]
print("\nby read domain (poor / all high-ceiling):")
print(pd.concat([p.read_domain.value_counts(), c[hi].read_domain.value_counts()], axis=1, keys=["poor", "all"]).assign(pct=lambda d: (d.poor / d["all"] * 100).round(1)))
print("\nmedians poor vs rest (high ceiling): genus_coverage, effective_genera, top_genus_share, prevalence, ceiling, route, direct")
for col in ["genus_coverage", "effective_genera", "top_genus_share", "prevalence_tiles", "ceiling", "r2_granite_route", "r2_granite_direct", "r2_temperature"]:
    print(f"  {col}: {p[col].median():.3f} vs {c[hi & ~c.poor][col].median():.3f}")
cat = c[hi].kegg_category.fillna("none").str.split("; ").explode()
pc = c[hi & c.poor].kegg_category.fillna("none").str.split("; ").explode()
x = pd.concat([pc.value_counts(), cat.value_counts()], axis=1, keys=["poor", "all"]).fillna(0)
x["pct"] = (x.poor / x["all"] * 100).round(1)
print("\nKEGG categories (>= 20 KOs), share poorly explained:")
print(x[x["all"] >= 20].sort_values("pct", ascending=False).to_string())
pw = c[hi].kegg_pathways.fillna("").str.split("; ").explode()
pp = c[hi & c.poor].kegg_pathways.fillna("").str.split("; ").explode()
y = pd.concat([pp.value_counts(), pw.value_counts()], axis=1, keys=["poor", "all"]).fillna(0)
y["pct"] = (y.poor / y["all"] * 100).round(1)
print("\nPathways (>= 10 KOs), highest share poorly explained:")
print(y[(y["all"] >= 10) & (y.index != "")].sort_values("pct", ascending=False).head(25).to_string())
print("\ntop carrier genera among poor:")
print(p.top_genus.value_counts().head(12).to_string())
print("\nexamples, named genes, lowest oracle share, highest ceiling:")
q = p[~p.gene.astype(str).str.match(r"^K\d{5}$")].sort_values(["frac"]).head(70)
print(q[["gene", "name", "read_domain", "top_genus", "oracle", "ceiling", "r2_granite_route", "r2_temperature", "genus_coverage"]].round(2).to_string(max_colwidth=45))
c[["gene", "name", "read_domain", "top_genus", "oracle", "ceiling", "frac", "poor"]].to_csv(REPO / "data/results/ko_composition/oracle_poor.csv")
