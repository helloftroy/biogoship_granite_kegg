#!/usr/bin/env python3
"""Share of genus-composition variance (Hellinger space) explained by the R85 Bio-GO-SHIP NMF and the R93 joint NMF.
Uncentred = 1 - RSS/sum(X^2); centred = 1 - RSS/sum((X - column mean)^2). Results: RESULTS.md, R85 addendum (2026-12-18)."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
warnings.filterwarnings("ignore")
import ko_community_nmf as kc
import joint_nmf as jn
import main_model as mm
from water_mass_test import features

def ve(X, R, msk=None):
    if msk is not None: X, R = X[msk], R[msk]
    rss = ((X - R) ** 2).sum()
    return 1 - rss / (X ** 2).sum(), 1 - rss / ((X - X.mean(0)) ** 2).sum()

# k=5 Bio-GO-SHIP only (R85, hel)
ks = pd.read_csv(REPO / "data/targets/ko_samples.csv").set_index("sample_key")
fs = features()
mm.TARGETS["genus_comp"] = kc.SRC / "genus_clr_samples.csv"
dg = mm.setup("genus_comp", fs, ks)
X = np.sqrt(kc.shares(dg["ya"]))
for k in (4, 5, 6, 8):
    m, W = kc.nmf_fit(X, k, "hel")
    u, c = ve(X, W @ m.components_)
    print(f"BGS-only k={k}: uncentred {u:.4f}, centred {c:.4f}  ({X.shape})")

# joint k=8
b = jn.build_rows(); sh, dset = b["shares"], b["set"]
keep = np.zeros(sh.shape[1], bool)
for nm in ["Bio-GO-SHIP", "EMO BON", "JGI", "Tara Pacific"]:
    keep |= ((sh[dset == nm] >= 1e-3).mean(0) >= 0.25).to_numpy()
cols = sh.columns[keep]; G = sh[cols].copy(); G["other"] = sh.drop(columns=cols).sum(1)
XJ = np.sqrt(G.to_numpy())
for k in (5, 8):
    m, W = jn.fit(XJ, k); R = W @ m.components_
    for nm in [None, "Bio-GO-SHIP", "Tara Pacific", "EMO BON", "JGI"]:
        msk = None if nm is None else (dset == nm).to_numpy()
        u, c = ve(XJ, R, msk)
        print(f"joint k={k} {nm or 'all'}: uncentred {u:.4f}, centred {c:.4f}")
