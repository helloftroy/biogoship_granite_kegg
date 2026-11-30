#!/usr/bin/env python3
"""R81: is the signal that the in-sample technical removal takes out of a taxon biological or platform? (R77 addendum)

For every taxon of R77 (domain to genus, the KO-model samples):
  full data   Granite and temperature held-out R2 (cv penalty, 13 cruises) on raw targets and on targets with the
              technical part (platform + read-pair spline) removed; drop = R2 raw - R2 adjusted (Granite).
  per group   fit and score inside one platform group only, cruise held out: the 7 NovaSeq X cruises, then the 6
              NovaSeq 6000 cruises. No platform term (constant within a group); the read-pair spline is removed
              in-sample within the group. Granite vs temperature.
If Granite still beats temperature inside a platform group, the signal is biological and the removal was taking it
out; if not, it was mostly platform.

Outputs: data/results/taxa_main_model/platform_test.csv, platform_summary.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/taxa_platform_test.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "taxa_main_model"
RANKS = ["domain", "phylum", "class", "order", "family", "genus"]
MODELS = [("granite", "cv"), ("temp", "cv")]
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def r2(y, p):
    return 1 - ((y - p) ** 2).sum(0) / ((y - y.mean(0)) ** 2).sum(0)


def subset(d, m):
    s = dict(d)
    for k in ("emb", "temp", "sat", "y", "cr", "mld", "logtot", "plat", "k"):
        s[k] = d[k][m]
    s["unit"] = d["unit"].iloc[np.where(m)[0]]
    X = np.hstack([np.ones((m.sum(), 1)), SplineTransformer(n_knots=8, degree=3).fit_transform(s["logtot"][:, None])])
    beta, *_ = np.linalg.lstsq(X, s["y"], rcond=None)
    s["ya"] = s["y"] - (X @ beta - s["y"].mean(0))
    return s


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    rows = []
    for rank in RANKS:
        mm.TARGETS["t"] = OUT / "targets" / f"taxa_{rank}_clr.csv"
        d = mm.setup("t", fs, ks)
        names = d["kos"]
        out = pd.DataFrame({"rank": rank, "taxon": names})
        pa, _ = mm.loco(d, d["ya"], MODELS)
        pr, _ = mm.loco(d, d["y"], MODELS[:1])
        out["r2_granite_adj"], out["r2_temp_adj"] = r2(d["ya"], pa[MODELS[0]]), r2(d["ya"], pa[MODELS[1]])
        out["r2_granite_raw"] = r2(d["y"], pr[MODELS[0]])
        out["drop"] = out["r2_granite_raw"] - out["r2_granite_adj"]
        for lab, m in [("x", ~d["plat"]), ("6000", d["plat"])]:
            s = subset(d, m)
            p, _ = mm.loco(s, s["ya"], MODELS)
            out[f"r2_granite_{lab}"], out[f"r2_temp_{lab}"] = r2(s["ya"], p[MODELS[0]]), r2(s["ya"], p[MODELS[1]])
            out[f"tiles_{lab}"], out[f"cruises_{lab}"] = m.sum(), len(np.unique(s["cr"]))
        rows.append(out)
        say(f"{rank}: {len(names)} taxa; groups X {(~d['plat']).sum()} tiles / {len(np.unique(d['cr'][~d['plat']]))} cruises, "
            f"6000 {d['plat'].sum()} / {len(np.unique(d['cr'][d['plat']]))}")  # fmt: skip
    t = pd.concat(rows)
    t.round(4).to_csv(OUT / "platform_test.csv", index=False)
    t["short"] = t["taxon"].str.split(";").str[-1]
    cols = ["rank", "short", "r2_granite_raw", "r2_granite_adj", "r2_temp_adj", "drop", "r2_granite_x", "r2_temp_x",
            "r2_granite_6000", "r2_temp_6000"]  # fmt: skip
    say("\nnamed taxa:")
    say(t[t["short"].isin(["Pelagophyceae", "Pelagomonas", "Mamiellophyceae", "Micromonas", "Prochlorococcus_A"])][cols].round(3).to_string(index=False))
    big = t[t["drop"] >= 0.1].copy()
    big["gx"], big["g6"] = big["r2_granite_x"] - big["r2_temp_x"], big["r2_granite_6000"] - big["r2_temp_6000"]
    say(f"\ntaxa whose Granite R2 drops by >= 0.1 after technical removal: {len(big)} (of {len(t)})")
    say(f"  Granite - temperature inside NovaSeq X: median {big['gx'].median():+.3f}, >= +0.05 for {(big['gx'] >= 0.05).sum()}; "
        f"inside NovaSeq 6000: median {big['g6'].median():+.3f}, >= +0.05 for {(big['g6'] >= 0.05).sum()}; both {((big['gx'] >= 0.05) & (big['g6'] >= 0.05)).sum()}")  # fmt: skip
    say(f"  Granite R2 inside groups: X median {big['r2_granite_x'].median():.3f}, 6000 median {big['r2_granite_6000'].median():.3f}; "
        f"> 0.1 in both: {((big['r2_granite_x'] > 0.1) & (big['r2_granite_6000'] > 0.1)).sum()}")  # fmt: skip
    say(big.sort_values("drop", ascending=False)[cols].head(25).round(3).to_string(index=False))
    allg = t.assign(gx=t["r2_granite_x"] - t["r2_temp_x"], g6=t["r2_granite_6000"] - t["r2_temp_6000"])
    say(f"\nall taxa: median Granite R2 full adj {allg['r2_granite_adj'].median():.3f}, X {allg['r2_granite_x'].median():.3f}, "
        f"6000 {allg['r2_granite_6000'].median():.3f}; Granite - temp: full {(allg['r2_granite_adj'] - allg['r2_temp_adj']).median():+.3f}, "
        f"X {allg['gx'].median():+.3f}, 6000 {allg['g6'].median():+.3f}")  # fmt: skip
    (OUT / "platform_summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
