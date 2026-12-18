#!/usr/bin/env python3
"""Per core KO: does a direct satellite model (Granite 32 PCs, or raw OLCI bands + SST) beat the hel k = 5 community
route? Counts genes where it does by a margin, with the satellite R2 itself >= 0.1. RESULTS.md, R85 addendum part 2."""
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
t = pd.read_csv(REPO / "tables/table_S_gene_predictability.csv")
c = t[t.gene_set == "core"].set_index("ko")
n = pd.read_csv(REPO / "data/results/ko_composition/nmf/nmf_route_ko.csv").set_index("ko")
c["oracle"] = n["r2_oracle_hel_k5"]
r, dr, rs, o = c.r2_granite_route, c.r2_granite_direct, c.r2_raw_satellite, c.oracle
sat = np.maximum(dr, rs)
print(f"{len(c)} core KOs; median R2 route {r.median():.4f}, Granite direct {dr.median():.4f}, raw satellite {rs.median():.4f}, oracle {o.median():.4f}")
print(f"route >= Granite direct {(r >= dr).mean():.3f}; route >= raw {(r >= rs).mean():.3f}")
for thr in (0.1, 0.05):
    m = ((sat - r) >= thr) & (sat >= 0.1)
    md, mr = ((dr - r) >= thr) & (dr >= 0.1), ((rs - r) >= thr) & (rs >= 0.1)
    print(f"satellite ahead by >= {thr} (and R2 >= 0.1): {m.sum()} ({m.mean() * 100:.1f}%); Granite direct {md.sum()}, raw {mr.sum()}")
    print("  " + ", ".join(c.loc[m].assign(g=(sat - r)[m]).sort_values("g", ascending=False).gene.astype(str)))
print(f"route below oracle by >= 0.1: {((o - r) >= 0.1).sum()}; oracle < 0.1 with ceiling >= 0.3: {((o < 0.1) & (c.ceiling >= 0.3)).sum()} of {(c.ceiling >= 0.3).sum()}")
