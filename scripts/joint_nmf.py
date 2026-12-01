#!/usr/bin/env python3
"""R93: joint NMF of Bio-GO-SHIP and the external sets. Do the new sets add a few new community states on top of the
Bio-GO-SHIP ones, or does everything change?

Genus reads per sample (KO reads per genus, cov50 level-6 files; keys as ko_carrier.taxkey, unassigned dropped):
  Bio-GO-SHIP: the KO-target samples (stash data/targets/taxa/ko_by_taxon, libraries summed per sample), averaged per
  main-model tile (1,215 tiles)
  external: kept samples (data/external/targets/<set>_samples.csv), averaged per tile and filter fraction (as R90)
Genus columns: genera with >= 0.1 % of genus reads in >= 25 % of the rows of at least one dataset; the rest pooled
as 'other'. No technical adjustment (shares as observed, the same for every dataset).
Input to NMF: square-root shares (Hellinger), Frobenius loss, init nndsvda, as R85.

For k = 3 ... 15, joint fit on all rows:
  per dataset: median reconstruction residual ||x - WH||^2
  per component: share of its total weight in each dataset (weights normalised to fractions per row, summed per
  dataset, divided by dataset size, so a component's 'home' is where its mean fraction is highest), top genera,
  best cosine match to the five Bio-GO-SHIP-only states (refit in the same genus space)
  stability: 5 refits on bootstrap resamples of rows, components matched (Hungarian on cosine), mean matched cosine
Also: the five Bio-GO-SHIP-only states (fitted on Bio-GO-SHIP rows only, joint genus space) applied to every
dataset, for the residual baseline.

Outputs: data/results/joint_nmf/{genus_reads_rows.pkl (cache), k_scan.csv, components_k<k>.csv, weights_k<k>.csv,
summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/joint_nmf.py
"""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import ko_carrier as kc  # noqa: E402

warnings.filterwarnings("ignore", category=ConvergenceWarning)
EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "joint_nmf"
SETS = {"emo_bon": "EMO BON", "jgi_flinkstrom": "JGI", "tara_pacific": "Tara Pacific"}
KS = list(range(3, 16))
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def genus_reads(path):
    t = pd.read_csv(path, sep="\t", usecols=["taxon", "count"])
    g = kc.taxkey(t["taxon"], 6)
    return t.loc[g != "unassigned", "count"].groupby(g[g != "unassigned"]).sum()


def build_rows():
    cache = OUT / "genus_reads_rows.pkl"
    if cache.exists():
        return pd.read_pickle(cache)
    import main_model as mm
    from water_mass_test import features

    # Bio-GO-SHIP
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    tile_of = d["rows"].drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    info = kc.libraries()
    info = info[info["sample_key"].isin(tile_of.index)]
    per_sample = {}
    for n, (lib, r) in enumerate(info.iterrows()):
        f = kc.STASH / lib / "level_6_genus_ko_counts.tsv.gz"
        if not f.exists():
            continue
        s = genus_reads(f)
        per_sample[r["sample_key"]] = per_sample.get(r["sample_key"], 0) + s if r["sample_key"] in per_sample else s
        if n % 200 == 0:
            print(f"  Bio-GO-SHIP libraries {n:,} / {len(info):,}", flush=True)
    S = pd.DataFrame(per_sample).T.fillna(0.0)
    P = S.div(S.sum(1), axis=0)
    P["__row"] = ["BGS|" + str(tile_of[s]) for s in P.index]
    P["__set"] = "Bio-GO-SHIP"
    P["__section"] = [str(d["cr"][d["unit"].index.get_loc(tile_of[s])]) for s in P.index]
    frames = [P]
    for st, lab in SETS.items():
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        e = pd.read_csv(EXT / st / "embeddings_sst_l4" / "sample_embeddings.csv")
        e = e[e["is_best"] == 1].drop_duplicates("sample_id").set_index("sample_id")["embedding_row"]
        runs = {pd.read_csv(f, sep="\t").iloc[0]["run"]: pd.read_csv(f, sep="\t").iloc[0]["sample_id"]
                for f in (EXT / st / "mapping").glob("*/summary.tsv")}  # fmt: skip
        per = {}
        for run, sid in runs.items():
            f = EXT / st / "ko_pipeline" / "cov50" / run / "level_6_genus_ko_counts.tsv.gz"
            if sid in smp.index and sid in e.index and f.exists():
                s = genus_reads(f)
                per[sid] = per[sid] + s if sid in per else s
        S = pd.DataFrame(per).T.fillna(0.0)
        P = S.div(S.sum(1), axis=0)
        frac = smp["size_fraction"].astype(str) if "size_fraction" in smp else pd.Series("", index=smp.index)
        P["__row"] = [f"{lab}|{e[s]}|{frac.get(s, '')}" for s in P.index]
        P["__set"] = lab
        P["__section"] = smp["section"].reindex(P.index).astype(str).to_numpy()
        frames.append(P)
        say(f"{lab}: {len(P)} samples")
    A = pd.concat(frames).fillna(0.0)
    meta_cols = ["__row", "__set", "__section"]
    num = A.drop(columns=meta_cols).astype(float)
    rows = num.groupby(A["__row"]).mean()
    meta = A[meta_cols].drop_duplicates("__row").set_index("__row").loc[rows.index]
    out = {"shares": rows, "set": meta["__set"], "section": meta["__section"]}
    pd.to_pickle(out, cache)
    return out


def fit(X, k, seed=0):
    m = NMF(n_components=k, init="nndsvda", beta_loss="frobenius", solver="cd", max_iter=2000, tol=1e-5, random_state=seed)
    W = m.fit_transform(X)
    return m, W


def fractions(W, H):
    s = H.sum(1)
    Wn = W * s[None, :]
    return Wn / np.maximum(Wn.sum(1, keepdims=True), 1e-12), H / s[:, None]


def cosmat(A, B):
    A = A / np.linalg.norm(A, axis=1, keepdims=True)
    B = B / np.linalg.norm(B, axis=1, keepdims=True)
    return A @ B.T


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    b = build_rows()
    sh, dset = b["shares"], b["set"]
    names = list(dict.fromkeys(["Bio-GO-SHIP", *SETS.values()]))
    keep = np.zeros(sh.shape[1], bool)
    for nm in names:
        keep |= ((sh[dset == nm] >= 1e-3).mean(0) >= 0.25).to_numpy()
    cols = sh.columns[keep]
    G = sh[cols].copy()
    G["other"] = sh.drop(columns=cols).sum(1)
    X = np.sqrt(G.to_numpy())
    say(f"rows: " + ", ".join(f"{nm} {(dset == nm).sum()}" for nm in names) + f"; genus columns {len(cols)} + other "
        f"(of {sh.shape[1]} genera seen); 'other' share median by set: "
        + ", ".join(f"{nm} {G.loc[dset == nm, 'other'].median():.3f}" for nm in names))  # fmt: skip
    new_cols = [c for c in cols if not ((sh.loc[dset == "Bio-GO-SHIP", c] >= 1e-3).mean() >= 0.25)]
    say(f"genus columns common only outside Bio-GO-SHIP: {len(new_cols)}")
    isb = (dset == "Bio-GO-SHIP").to_numpy()
    # Bio-GO-SHIP-only five states in the joint genus space
    m5, _ = fit(X[isb], 5)
    H5 = m5.components_
    R5 = m5.transform(X) @ H5
    res5 = ((X - R5) ** 2).sum(1)
    say("Bio-GO-SHIP-only 5 states, residual median: " + ", ".join(f"{nm} {np.median(res5[(dset == nm).to_numpy()]):.4f}" for nm in names))
    rows = []
    rng = np.random.default_rng(0)
    for k in KS:
        m, W = fit(X, k)
        F, Hn = fractions(W, m.components_)
        res = ((X - W @ m.components_) ** 2).sum(1)
        row = {"k": k}
        for nm in names:
            msk = (dset == nm).to_numpy()
            row[f"res_{nm}"] = np.median(res[msk])
        home = pd.DataFrame(F, index=G.index).groupby(dset.to_numpy()).mean()  # mean fraction per dataset
        homes = home.idxmax(0)
        cos5 = cosmat(m.components_, H5)
        row["n_match_bgs5_0.9"] = int((cos5.max(0) >= 0.9).sum())  # how many BGS states reappear
        row["n_bgs_home"] = int((homes == "Bio-GO-SHIP").sum())
        for nm in SETS.values():
            row[f"n_home_{nm}"] = int((homes == nm).sum())
        stab = []
        for rep in range(5):
            idx = rng.choice(len(X), len(X), replace=True)
            mb, _ = fit(X[idx], k, seed=rep + 1)
            c = cosmat(m.components_, mb.components_)
            ri, ci = linear_sum_assignment(-c)
            stab.append(c[ri, ci])
        stab = np.mean(stab, 0)
        row["stability_mean"], row["stability_min"] = stab.mean(), stab.min()
        rows.append(row)
        comp = []
        for j in range(k):
            top = pd.Series(Hn[j], index=G.columns).sort_values(ascending=False).head(6)
            comp.append({"component": j + 1, "home": homes[j], **{f"mean_frac_{nm}": home.loc[nm, j] for nm in names},
                         "best_cos_bgs5": cos5[j].max(), "bgs5_state": int(cos5[j].argmax()) + 1, "stability": stab[j],
                         "top_genera": "; ".join(f"{g.split(';')[-1]} {v:.3f}" for g, v in top.items())})  # fmt: skip
        comp = pd.DataFrame(comp)
        comp.round(4).to_csv(OUT / f"components_k{k}.csv", index=False)
        pd.DataFrame(F, index=G.index, columns=[f"c{j + 1}" for j in range(k)]).assign(set=dset.to_numpy(), section=b["section"].to_numpy()).round(5).to_csv(OUT / f"weights_k{k}.csv")
        say(f"\nk {k}: residual median " + ", ".join(f"{nm} {row[f'res_{nm}']:.4f}" for nm in names) + f"; BGS states reappearing "
            f"(cos >= 0.9) {row['n_match_bgs5_0.9']} of 5; homes " + ", ".join(f"{nm} {int((homes == nm).sum())}" for nm in names)
            + f"; stability mean {stab.mean():.3f}, min {stab.min():.3f}")  # fmt: skip
        if k in (5, 6, 7, 8, 9, 10, 12):
            for _, r in comp.sort_values(["home", "component"]).iterrows():
                say(f"   c{r['component']:>2} home {r['home']:13s} mean frac " + " / ".join(f"{r[f'mean_frac_{nm}']:.2f}" for nm in names)
                    + f" | BGS-state cos {r['best_cos_bgs5']:.2f} (s{r['bgs5_state']}) | stab {r['stability']:.2f} | {r['top_genera']}")  # fmt: skip
    pd.DataFrame(rows).round(4).to_csv(OUT / "k_scan.csv", index=False)
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
