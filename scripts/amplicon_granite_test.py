#!/usr/bin/env python3
"""Coverage project R129: 16S amplicon profiles vs KO-pipeline profiles through Granite (HARMONIZATION.md T1-T7, with
the KO pipeline in place of SingleM after R127; user, 2026-12-17).

Samples: Bio-GO-SHIP I07N-2018 and I09N-2016 water with a 16S amplicon run and a KO-target metagenome
(data/external/biogoship_16s/samples.csv, 16S run -> metagenome run -> library -> sample_key), in the main model's set.
Both sides prokaryotes only.
Profile types (T1), each as CLR over the features in >= 90% of the samples on BOTH sides (so the two sides have the
same columns):
  genus   16S: GTDB SINTAX genus shares (amplicon/genus_shares.csv.gz); KO: genus read counts (genus_counts.tsv);
          GTDB suffixes dropped on both sides (singlem_check.base)
  units   rank-matched units (scripts/rank_matched.py: SILVA consistency + crosswalk, two-sided tree cut, tau 0.8), cut
          here with the KO pipeline's pooled genus reads as the second side instead of SingleM; KO reads summed onto
          the units (KO genera named *_X, unresolved, stop at their family)
Model (T4): Granite 32 PCs, ridge; tile-averaged targets WITHOUT the metagenome technical correction (it is a
metagenome read-depth term and would not apply to 16S; both sides treated alike). Hold-out: (T3) one cruise at a time
(two folds), and, because that fails for every target including KO (R129), latitude blocks of the two cruises pooled
(5 folds). See holdout().
Scores per feature: R2 pooled over both held-out folds, and within cruise (each fold's own mean removed: skill on
the pattern, free of a per-cruise offset, T5).
Merging test (T6): Granite trained on the training cruise's 16S targets moved to the KO scale by a per-feature offset
(mean KO - 16S CLR over the training pairs), scored against the KO targets of the held-out cruise; compared with
training on KO itself and on uncorrected 16S.
Outputs: data/results/amplicon_granite/{feature_r2.csv, scores.csv, units_ko.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/amplicon_granite_test.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
import rank_matched as rm  # noqa: E402
from singlem_check import base  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
TX = REPO / "data" / "targets" / "taxa"
OUT = REPO / "data" / "results" / "amplicon_granite"
PROK = ("Bacteria", "Archaea")
BAD = ("uncultured", "unclassified", "environmental")
PRE = ["d__", "p__", "c__", "o__", "f__", "g__"]
MIN_PREV, N_BLOCKS = 0.9, 5
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def pairs():
    s = pd.read_csv(EXT / "biogoship_16s" / "samples.csv")
    runs = pd.read_csv(EXT / "biogoship_public" / "reads" / "runs.csv", dtype=str).drop_duplicates("run_accession")
    lib = runs.set_index("run_accession")["sample_id"]
    key = pd.read_csv(EXT / "biogoship_public" / "samples.csv").set_index("sample_id")["sample_key"]
    s["library"] = s["metagenome_run"].map(lib)
    s["sample_key"] = s["library"].map(key)
    return s.dropna(subset=["sample_key"])


def ko_counts(libs):
    """KO-pipeline prokaryote genus read counts per library, columns = GTDB paths (d__...;g__...)."""
    c = pd.read_csv(TX / "genus_counts.tsv", sep="\t", index_col=0)
    c = c.loc[c.index.intersection(libs)]
    parts = c.columns.str.split(";")
    c = c.loc[:, parts.str[0].isin(PROK)]
    return c


def ko_paths(cols):
    """GTDB path per KO column; an unresolved genus (*_X, uncultured ...) stops at its family."""
    out = []
    for col in cols:
        v = [x.strip() for x in col.split(";")]
        if not v[-1] or v[-1].endswith("_X") or "_X" in v[-1][-3:] or v[-1].lower().startswith(BAD):
            v = v[:-1]
        out.append(";".join(p + x for p, x in zip(PRE, v)))
    return out


def clr(sh, pseudo):
    logs = np.log(sh.to_numpy() + np.asarray(pseudo)[:, None])
    return pd.DataFrame(logs - logs.mean(1, keepdims=True), index=sh.index, columns=sh.columns)


def setup(name, table, fs, ks):
    path = OUT / "targets" / f"{name}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    table.round(6).rename_axis("sample_key").to_csv(path)
    mm.TARGETS[name] = path
    return mm.setup(name, fs, ks)


def holdout(d, y_train_by_fold, ref, design):
    """Held-out Granite predictions; y_train_by_fold(f, tr) gives the training targets for fold f.
    design "cruise": one cruise held out (T3; two folds). design "blocks": both cruises pooled, N_BLOCKS latitude
    blocks of the tiles held out in turn (the held-out tiles are contiguous stretches of the cruise tracks).
    The embedding scaling and 64-component PCA are fitted on all Bio-GO-SHIP tiles outside the held-out cruise (cruise
    design) or the held-out tiles (blocks design), unsupervised; two cruises give too few tiles for the main model's
    PCA. First 32 PCs, scaled on the training tiles; ridge penalty per target by inner CV over the training folds
    (latitude blocks of the training tiles for the cruise design)."""
    cr = d["cr"]
    lat = d["unit"]["sample_lat"].to_numpy()
    folds = cr if design == "cruise" else pd.qcut(lat, N_BLOCKS, labels=False).astype(str)
    pred = np.full_like(d["y"], np.nan)
    for f in np.unique(folds):
        te, tr = np.where(folds == f)[0], np.where(folds != f)[0]
        if design == "cruise":
            r = ref["emb"][ref["cr"] != f]
            groups = pd.qcut(lat[tr], N_BLOCKS, labels=False, duplicates="drop")
        else:
            r = ref["emb"][~ref["tile"].isin(d["unit"].index[te])]
            groups = folds[tr]
        sc = StandardScaler().fit(r)
        pca = PCA(n_components=64, random_state=0).fit(sc.transform(r))
        z = pca.transform(sc.transform(d["emb"]))[:, :32]
        s2 = StandardScaler().fit(z[tr])
        p, _ = mm.ridge(s2.transform(z[tr]), y_train_by_fold(f, tr), s2.transform(z[te]), "cv", groups)
        pred[te] = p
    return pred


def scores(y, p, cr):
    pooled = 1 - ((y - p) ** 2).sum(0) / ((y - y.mean(0)) ** 2).sum(0)
    num, den = np.zeros(y.shape[1]), np.zeros(y.shape[1])
    for c in np.unique(cr):
        m = cr == c
        yc, pc = y[m] - y[m].mean(0), p[m] - p[m].mean(0)
        num += ((yc - pc) ** 2).sum(0)
        den += (yc**2).sum(0)
    return pooled, 1 - num / den


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    P = pairs()
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    amp = pd.read_csv(EXT / "biogoship_16s" / "amplicon" / "genus_shares.csv.gz", index_col=0)
    ko = ko_counts(P["library"].unique())
    P = P[P["run_accession"].isin(amp.index) & P["library"].isin(ko.index) & P["sample_key"].isin(ks.index)]
    P = P.drop_duplicates("sample_key")
    say(f"Pairs (16S run + KO-target metagenome, main-model sample): {len(P)} "
        f"({', '.join(f'{k} {v}' for k, v in ks.loc[P['sample_key'], 'cruise'].value_counts().items())})")
    ko_tot = ko.loc[P["library"]].sum(1).to_numpy()

    # genus: base names, prokaryote genera named on both sides
    a = amp.loc[P["run_accession"]].drop(columns="unassigned", errors="ignore").set_axis(P["sample_key"].to_numpy())
    a = a.T.groupby(a.columns.map(base)).sum().T
    kg = ko.loc[P["library"]].set_axis(P["sample_key"].to_numpy())
    gname = kg.columns.str.split(";").str[-1].str.strip()
    okg = (gname != "") & ~gname.str.contains(r"_X+$") & ~gname.str.lower().str.startswith(BAD)
    kg = kg.loc[:, okg]
    kg.columns = gname[okg].map(base)
    kg = kg.T.groupby(level=0).sum().T
    a_sh, k_sh = a.div(a.sum(1), axis=0), kg.div(kg.sum(1), axis=0)
    both = a_sh.columns[(a_sh > 0).mean() >= MIN_PREV].intersection(k_sh.columns[(k_sh > 0).mean() >= MIN_PREV])
    say(f"genus: {len(both)} genera in >= {MIN_PREV:.0%} of samples on both sides")

    # units: the 16S cut with the KO pool as the second side
    rep = {}
    paths = rm.asv_paths(rep)
    A = pd.read_csv(rm.AMP / "asv_table.tsv.gz", sep="\t", index_col=0)
    A = A.loc[A.index.intersection(paths.index)]
    w = A.sum(1).groupby(paths.reindex(A.index)).sum()
    kp = ko.loc[P["library"]].set_axis(P["sample_key"].to_numpy())
    kp.columns = ko_paths(kp.columns)
    kp = kp.T.groupby(level=0).sum().T
    pool = kp.div(kp.sum(1), axis=0).mean()
    units = rm.cut(w, 0.8, pool)
    by_path = A.groupby(paths.reindex(A.index)).sum()
    U16 = {}
    for run in P["run_accession"]:
        s, *_ = rm.to_units(by_path[run], units)
        U16[run] = s
    U16 = pd.DataFrame(U16).T.fillna(0).loc[P["run_accession"]].set_axis(P["sample_key"].to_numpy())
    UK, placed = {}, {}
    for k, row in kp.iterrows():
        s, pl, *_ = rm.to_units(row[row > 0], units)
        UK[k], placed[k] = s, pl
    UK = pd.DataFrame(UK).T.fillna(0).loc[P["sample_key"]]
    ub = U16.columns[(U16 > 0).mean() >= MIN_PREV].intersection(UK.columns[(UK > 0).mean() >= MIN_PREV])
    pd.DataFrame({"unit": units}).to_csv(OUT / "units_ko.csv", index=False)
    say(f"units: {len(units)} from the 16S + KO cut (tau 0.8); KO prokaryote genus reads placed in a unit, median "
        f"{np.median(list(placed.values())):.3f}; {len(ub)} units in >= {MIN_PREV:.0%} on both sides")

    # 16S pseudocount: half a read of the run's prokaryote reads assigned (genus / unit table totals unknown as counts)
    n16 = A.reindex(columns=P["run_accession"]).sum(0).to_numpy()
    tables = {
        "genus_16s": clr(a_sh[both], 0.5 / n16), "genus_ko": clr(k_sh[both], 0.5 / ko_tot),
        "units_16s": clr(U16[ub], 0.5 / n16), "units_ko": clr(UK[ub], 0.5 / ko_tot),
    }
    fs = features()
    ks2 = ks.loc[P["sample_key"]]
    D = {n: setup(n, t, fs, ks2) for n, t in tables.items()}
    dom = pd.read_csv(TX / "taxa_domain_clr.csv", index_col="sample_key")  # any full-set target: only its tiles are used
    full = setup("ref_all", dom.loc[dom.index.intersection(ks.index)], fs, ks)
    ref = {"emb": full["emb"], "cr": full["cr"], "tile": pd.Series(full["unit"].index)}
    say(f"PCA reference: {len(full['emb'])} Bio-GO-SHIP tiles, {len(np.unique(full['cr']))} cruises")
    rows, feat = [], []
    for kind in ["genus", "units"]:
        d16, dko = D[f"{kind}_16s"], D[f"{kind}_ko"]
        assert (d16["unit"].index == dko["unit"].index).all()
        y16, yko, cr = d16["y"], dko["y"], dko["cr"]
        runs = {}
        for design in ["cruise", "blocks"]:
            h = lambda train, d_=d16: holdout(d_, train, ref, design)  # noqa: E731
            runs[f"{kind} | {design}: 16S -> 16S"] = (h(lambda f, tr: y16[tr]), y16)
            runs[f"{kind} | {design}: KO -> KO"] = (holdout(dko, lambda f, tr: yko[tr], ref, design), yko)
            runs[f"{kind} | {design}: 16S raw -> KO"] = (h(lambda f, tr: y16[tr]), yko)
            runs[f"{kind} | {design}: 16S + offset -> KO"] = (h(lambda f, tr: y16[tr] + (yko[tr] - y16[tr]).mean(0)), yko)
        for name, (p, y) in runs.items():
            pooled, within = scores(y, p, cr)
            rows.append({"test": name, "features": y.shape[1], "tiles": len(y), "median_r2_pooled": np.median(pooled),
                         "median_r2_within_cruise": np.median(within),
                         "explained_pooled": mm.explained(y, p)})  # fmt: skip
            feat += [{"test": name, "feature": f, "r2_pooled": a_, "r2_within": b_}
                     for f, a_, b_ in zip(d16["kos"], pooled, within)]  # fmt: skip
        say(f"{kind}: {y16.shape[1]} features, {len(y16)} tiles")
    T = pd.DataFrame(rows)
    say(T.round(3).to_string(index=False))
    F = pd.DataFrame(feat)
    wide = F.pivot(index="feature", columns="test", values="r2_pooled")
    say("Per feature, pooled R2 (largest KO -> KO first):")
    for kind in ["genus", "units"]:
        cols = [c for c in wide.columns if c.startswith(f"{kind} | blocks")]
        w_ = wide[cols].dropna().sort_values(f"{kind} | blocks: KO -> KO", ascending=False)
        w_.index = w_.index.str.split(";").str[-1]
        say(w_.round(3).to_string())
    T.round(5).to_csv(OUT / "scores.csv", index=False)
    F.round(5).to_csv(OUT / "feature_r2.csv", index=False)
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
