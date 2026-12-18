#!/usr/bin/env python3
"""Core KOs the taxonomy oracle (observed genus composition x per-genus gene content, Fig 2a) gets wrong, compared
with the Granite community-state route and Granite direct. RESULTS.md, R85 addendum part 3."""
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
a = pd.read_csv(REPO / "data/results/ko_composition/ko_composition_all.csv", index_col="ko")
a = a[a["set"] == "core"]
t = pd.read_csv(REPO / "tables/table_S_gene_predictability.csv")
c = t[t.gene_set == "core"].set_index("ko")
c["oracle"] = a["abund_r2_oracle"].reindex(c.index)
o, r, d, rs = c.oracle, c.r2_granite_route, c.r2_granite_direct, c.r2_raw_satellite
ce = c.ceiling.clip(lower=0.1)
print(f"{len(c)} core KOs (oracle missing {o.isna().sum()})")
print(f"oracle median R2 {o.median():.4f}; share of ceiling median {(o / ce).median():.4f} (IQR {(o / ce).quantile(.25):.3f}-{(o / ce).quantile(.75):.3f})")
print(f"route {r.median():.4f} ({(r / ce).median():.4f}); direct {d.median():.4f} ({(d / ce).median():.4f})")
for f in (0.5, 0.75):
    print(f"oracle >= {f} of ceiling: {((o / ce) >= f).mean() * 100:.1f}%")
print(f"oracle > route for {(o > r).mean() * 100:.1f}%, > direct for {(o > d).mean() * 100:.1f}%")
best = np.maximum(r, d)
for thr in (0.1, 0.05):
    m = ((best - o) >= thr) & (best >= 0.1)
    print(f"\nGranite (route or direct) beats oracle by >= {thr}, Granite R2 >= 0.1: {m.sum()} ({m.mean() * 100:.1f}%)")
    print(f"  of which oracle < route < direct (the urease/pho pattern): {(m & (o < r) & (r < d)).sum()}")
    s = c[m].assign(gain=(best - o)[m]).sort_values("gain", ascending=False)
    print(s[["gene", "name", "read_domain", "top_genus", "oracle", "r2_granite_route", "r2_granite_direct", "r2_raw_satellite", "r2_temperature", "ceiling"]].round(3).to_string(max_colwidth=40))
