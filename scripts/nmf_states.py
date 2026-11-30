#!/usr/bin/env python3
"""R85: characterise the NMF community states (all-tile fit of scripts/ko_community_nmf.py).

Per component: top genera by share in the component (H), most specific genera (share in the component / mean share
over all components, among genera with >= 0.2 % share in it), mean weight, Spearman correlation of the tile weights
with in-situ temperature, |latitude|, nitrate+nitrite, phosphate and the tile's eukaryotic genus share, and Granite's
held-out R2 for that component (LOCO, from nmf_weights_*.csv).

Outputs: data/results/ko_composition/nmf/nmf_states_<variant>_k<k>.csv (one row per component) and .txt (readable)
Usage: ~/miniforge3/bin/python3 scripts/nmf_states.py --variant kl --k 5 [--k 6 ...]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "ko_composition" / "nmf"


def short(g):
    return g.split(";")[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="kl")
    ap.add_argument("--k", type=int, nargs="+", default=[5])
    a = ap.parse_args()
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    mm.TARGETS["genus_comp"] = OUT.parent / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", features(), ks)
    G = dg["ya"]
    P = np.exp(G - G.max(1, keepdims=True))
    P /= P.sum(1, keepdims=True)
    genera = dg["kos"]
    euk = P[:, [g.startswith("Eukaryota") for g in genera]].sum(1)
    u = dg["unit"]
    cov = pd.DataFrame({"temperature": u["temperature_c"].to_numpy(), "abs_lat": u["sample_lat"].abs().to_numpy(),
                        "nitrate": u["nitrate_nitrite_umol_l"].to_numpy(), "phosphate": u["phosphate_umol_kg"].to_numpy(),
                        "euk_share": euk})  # fmt: skip
    for k in a.k:
        H = pd.read_csv(OUT / f"nmf_components_{a.variant}_k{k}.csv", index_col="genus")
        W = pd.read_csv(OUT / f"nmf_weights_{a.variant}_k{k}.csv", index_col="tile_key")
        assert (W.index == u.index).all()
        spec = H.div(H.mean(1), axis=0)
        rows, txt = [], []
        for c in H.columns:
            w = W[f"{c}_all"]
            o, p = W[f"{c}_obs_fold"].to_numpy(), W[f"{c}_granite"].to_numpy()
            top = H[c].sort_values(ascending=False).head(8)
            sp = spec[c][H[c] >= 0.002].sort_values(ascending=False).head(8)
            row = {"component": c, "mean_weight": w.mean(), "granite_r2": 1 - ((o - p) ** 2).sum() / ((o - o.mean()) ** 2).sum(),
                   "euk_share_of_component": H[c][[g.startswith("Eukaryota") for g in H.index]].sum(),
                   "top_genera": "; ".join(f"{short(g)} {v:.3f}" for g, v in top.items()),
                   "specific_genera": "; ".join(f"{short(g)} x{v:.1f}" for g, v in sp.items())}  # fmt: skip
            for col in cov:
                row[f"rho_{col}"] = cov[col].corr(w, method="spearman")
            rows.append(row)
            txt.append(f"{c}: mean weight {row['mean_weight']:.3f}, Granite R2 {row['granite_r2']:.3f}, eukaryotic share of the "
                       f"component {row['euk_share_of_component']:.3f}\n  rho: " + ", ".join(f"{col} {row[f'rho_{col}']:+.2f}" for col in cov)
                       + f"\n  top: {row['top_genera']}\n  specific: {row['specific_genera']}")  # fmt: skip
        pd.DataFrame(rows).round(4).to_csv(OUT / f"nmf_states_{a.variant}_k{k}.csv", index=False)
        (OUT / f"nmf_states_{a.variant}_k{k}.txt").write_text("\n".join(txt) + "\n")
        print(f"== {a.variant} k {k}\n" + "\n".join(txt) + "\n")


if __name__ == "__main__":
    main()
