#!/usr/bin/env python3
"""R91: do the external sets hold communities the five Bio-GO-SHIP states do not describe, and is their offset
technical?

1. Novelty. Each tile's square-root genus shares (Hellinger) are projected onto the five Bio-GO-SHIP NMF states;
   unexplained share = ||x - W H||^2 / ||x - mean_BGS||^2 (share of the tile's Hellinger distance from the Bio-GO-SHIP
   mean that the five states do not reproduce). Bio-GO-SHIP reference: leave-one-cruise-out (NMF refitted without the
   cruise, its tiles projected). Also the 'other' share (reads on genera outside the 648) and the genera most
   enriched in each set relative to Bio-GO-SHIP. Novel = beyond the 95th percentile of the Bio-GO-SHIP held-out tiles.
2. Technical vs biology, for the per-KO set-wide offsets of R90:
   a. composition-adjusted offset: offset of the state oracle (the tile's own observed composition through the
      Bio-GO-SHIP map). What composition explains is not technical; what remains is technical or within-genus.
   b. the offset vectors compared between sets and with the Bio-GO-SHIP platform effect (per-KO NovaSeq 6000 vs X
      coefficient of the in-sample technical fit) and the Bio-GO-SHIP depth effect (spline fit, high vs low depth).
   c. instrument within a set: Tara Pacific HiSeq 4000 (4) vs NovaSeq 6000 (77) samples; JGI NovaSeq (4) vs HiSeq
      2500 (84); mean CLR difference per KO, against the cross-set offsets.

Outputs: data/results/external_transfer/{novelty_tiles.csv, novelty_genera.csv, offsets.csv, novelty_summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/external_novelty.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from external_transfer import SETS, sqrt_shares  # noqa: E402
from ko_community_nmf import nmf_fit, norm  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "external_transfer"
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def recon(model, X):
    W = model.transform(X)
    return W @ model.components_


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, cr = d["kos"], d["cr"]
    mm.TARGETS["genus_comp"] = REPO / "data" / "results" / "ko_composition" / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    genera = dg["kos"]
    Xb = sqrt_shares(dg["ya"])
    mu = Xb.mean(0)
    # 1. Bio-GO-SHIP held-out reconstruction
    un_b, ab_b = np.full(len(Xb), np.nan), np.full(len(Xb), np.nan)
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        m, _ = nmf_fit(Xb[tr], 5, "hel")
        R = recon(m, Xb[te])
        un_b[te] = ((Xb[te] - R) ** 2).sum(1) / ((Xb[te] - mu) ** 2).sum(1)
        ab_b[te] = ((Xb[te] - R) ** 2).sum(1)
    model, _ = nmf_fit(Xb, 5, "hel")
    q95, a95 = np.quantile(un_b, 0.95), np.quantile(ab_b, 0.95)
    oth_b = (Xb**2)[:, genera.index("other")]
    say(f"Bio-GO-SHIP held-out absolute residual (Hellinger^2): median {np.median(ab_b):.4f}, 95th pct {a95:.4f}; distance from "
        f"mean median {np.median(((Xb - mu) ** 2).sum(1)):.4f}; 'other' share median {np.median(oth_b):.3f}")  # fmt: skip
    rows = [pd.DataFrame({"set": "Bio-GO-SHIP (held-out cruise)", "row": d["unit"].index.astype(str), "section": cr, "unexplained": un_b, "abs_residual": ab_b,
                          "other_share": np.exp(dg["ya"])[:, genera.index("other")] / np.exp(dg["ya"]).sum(1)})]  # fmt: skip
    say(f"Bio-GO-SHIP held-out unexplained share: median {np.median(un_b):.3f}, 95th pct {q95:.3f}; per cruise: "
        + ", ".join(f"{c} {np.median(un_b[cr == c]):.2f}" for c in np.unique(cr)))  # fmt: skip
    gb = pd.DataFrame(Xb**2, columns=genera).mean()
    enr = []
    for st, lab in SETS.items():
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        gen = pd.read_csv(EXT / "targets" / f"{st}_genus_clr_cov50.csv", index_col="sample_key")[genera]
        X = sqrt_shares(gen.to_numpy())
        R = recon(model, X)
        un = ((X - R) ** 2).sum(1) / ((X - mu) ** 2).sum(1)
        ab = ((X - R) ** 2).sum(1)
        say(f"{lab}: absolute residual median {np.median(ab):.4f} (x{np.median(ab) / np.median(ab_b):.1f} Bio-GO-SHIP); beyond its 95th pct "
            f"{(ab > a95).mean():.0%}; distance from Bio-GO-SHIP mean median {np.median(((X - mu) ** 2).sum(1)):.4f}")  # fmt: skip
        frac = smp["size_fraction"].reindex(gen.index).astype(str) if "size_fraction" in smp else pd.Series("", index=gen.index)
        rows.append(pd.DataFrame({"set": lab, "row": gen.index, "section": smp["section"].reindex(gen.index).to_numpy(),
                                  "fraction": frac.to_numpy(), "unexplained": un, "abs_residual": ab, "other_share": (X**2)[:, genera.index("other")]}))  # fmt: skip
        say(f"{lab}: unexplained median {np.median(un):.3f}; beyond Bio-GO-SHIP 95th pct {(un > q95).mean():.0%} of {len(un)} samples; "
            f"'other' share median {np.median((X**2)[:, genera.index('other')]):.3f}")  # fmt: skip
        if "size_fraction" in smp:
            for f in ["0.2-3", "3-200"]:
                m = (frac == f).to_numpy()
                if not m.any():
                    continue
                say(f"   filter {f}: unexplained median {np.median(un[m]):.3f}, beyond 95th pct {(un[m] > q95).mean():.0%} (n {m.sum()})")
        for sec, g in pd.Series(un, index=smp["section"].reindex(gen.index).to_numpy()).groupby(level=0):
            if len(g) >= 3:
                say(f"   {sec}: median {g.median():.3f} (n {len(g)})")
        ge = pd.DataFrame(X**2, columns=genera).mean()
        lr = np.log((ge + 1e-5) / (gb + 1e-5))
        top = lr[ge > 0.002].sort_values(ascending=False).head(10)
        say(f"   most enriched vs Bio-GO-SHIP (share in set; x fold): " + "; ".join(f"{g.split(';')[-1]} {ge[g]:.3f} x{np.exp(v):.0f}" for g, v in top.items()))
        enr.append(pd.DataFrame({"set": lab, "genus": top.index, "share_set": ge[top.index].to_numpy(), "share_bgs": gb[top.index].to_numpy()}))
    pd.concat(rows).round(4).to_csv(OUT / "novelty_tiles.csv", index=False)
    pd.concat(enr).round(5).to_csv(OUT / "novelty_genera.csv", index=False)

    # 2. offsets
    pk = pd.read_csv(OUT / "per_ko.csv", index_col="ko").reindex(kos)
    off = pd.DataFrame(index=pd.Index(kos, name="ko"))
    for st, lab in SETS.items():
        z = np.load(OUT / f"predictions_{st}.npz", allow_pickle=True)
        o, pdir, por = z["ko_obs"], z["ko_direct"], z["ko_oracle"]
        off[f"{st}_direct"] = (o - pdir).mean(0)
        off[f"{st}_oracle"] = (o - por).mean(0)
        say(f"{lab}: per-KO offset SD, direct {off[f'{st}_direct'].std():.3f}, after own composition (oracle) {off[f'{st}_oracle'].std():.3f}; "
            f"r(direct, oracle offset) {off[f'{st}_direct'].corr(off[f'{st}_oracle']):.3f}")  # fmt: skip
    # Bio-GO-SHIP technical effects
    y = d["y"]
    sp = SplineTransformer(n_knots=8, degree=3).fit(d["logtot"][:, None])
    X = np.hstack([np.ones((len(y), 1)), d["plat"][:, None].astype(float), sp.transform(d["logtot"][:, None])])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    off["bgs_platform_6000_minus_X"] = beta[1]
    lo, hi = np.quantile(d["logtot"], [0.1, 0.9])
    off["bgs_depth_high_minus_low"] = ((sp.transform([[hi]]) - sp.transform([[lo]])) @ beta[2:])[0]
    # instrument within a set
    for st, inst_a, inst_b in [("tara_pacific", "Illumina HiSeq 4000", "Illumina NovaSeq 6000"),
                               ("jgi_flinkstrom", "Illumina NovaSeq 6000", "Illumina HiSeq 2500")]:  # fmt: skip
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        ko = pd.read_csv(EXT / "targets" / f"{st}_ko_clr_cov50.csv", index_col="sample_key")[kos]
        a, b = smp.index[smp["instrument"] == inst_a], smp.index[smp["instrument"] == inst_b]
        a, b = a.intersection(ko.index), b.intersection(ko.index)
        if len(a) and len(b):
            off[f"{st}_{inst_a.split()[-1]}_minus_{inst_b.split()[-1]}"] = ko.loc[a].mean() - ko.loc[b].mean()
            say(f"{st}: instrument contrast {inst_a} ({len(a)}) - {inst_b} ({len(b)}): per-KO SD {off.iloc[:, -1].std():.3f}")
    off.round(4).to_csv(OUT / "offsets.csv")
    say("\ncorrelation between per-KO offset vectors:")
    say(off.corr().round(2).to_string())
    (OUT / "novelty_summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
