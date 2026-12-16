#!/usr/bin/env python3
"""Functional signatures of the eight joint community states (RESULTS.md R95 addendum, 2026-12-15).

Rows are those of the joint NMF (scripts/joint_nmf.py): 1,215 Bio-GO-SHIP tiles plus the external tile / size-fraction
rows. Per row, KO composition = KO reads (cov50 level-6 files, all taxa including genus-unassigned, all KOs) / all KO
reads, samples averaged per row as for the genus shares. Each state's KO profile is the non-negative least-squares
unmixing of the row KO shares on the row state fractions (weights_k8.csv), per KO, so a state's profile is the KO
composition of a hypothetical pure sample of that state; profiles are renormalised to sum to 1.
Genus profile of a state: the NMF component (square-root space) squared and normalised.

Reported per state (names from scripts/state_names.py):
  top genera by share, and by excess share (share minus mean share in the other seven states)
  top KOs by share (literal highest proportion)
  most enriched KOs: log2(share / mean share of the other seven), among KOs with share >= 1e-4 in the state (floor 1e-5)
  KEGG pathways (BRITE level C, metabolism, genetic / environmental information processing, cellular processes):
    summed KO share, enrichment as above, pathways with >= 5 KOs
  a curated panel of marker genes for light harvesting, carbon fixation, nitrogen, phosphorus, iron, C1 / sulfur and
    motility, in reads per million KO reads
Outputs: data/results/joint_nmf/state_functions_{ko,genus,pathway,panel}.csv, state_functions.txt
Usage:   OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/state_functions.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import joint_nmf as jn  # noqa: E402
import ko_carrier as kc  # noqa: E402
import offset_causes as oc  # noqa: E402
from state_names import K8, NAME_K8  # noqa: E402

OUT = REPO / "data" / "results" / "joint_nmf"
LOG = []
PANEL = {
    "Light harvesting / photosynthesis": {
        "psbA": "K02703", "psaA": "K02689", "cpcA (phycocyanin)": "K02284", "cpeA (phycoerythrin)": "K05376",
        "pcbA (Prochlorococcus antenna)": "K08918", "pcbB": "K08919", "LHCA1 (eukaryotic antenna)": "K08907", "LHCB1": "K08912",
        "bop (rhodopsin)": "K04641", "pufL (anoxygenic, AAP)": "K08928", "pufM": "K08929"},
    "Carbon fixation": {"rbcL": "K01601", "rbcS": "K01602", "ccmK (carboxysome)": "K08696", "prk": "K00855"},
    "Nitrogen": {"nifH": "K02588", "amoA/pmoA": "K10944", "narB": "K00367", "nasA": "K00372", "NR (eukaryotic)": "K10534",
                 "nirA": "K00366", "nirK": "K00368", "amt": "K03320", "urtA": "K11959", "ureC": "K01428",
                 "glnA": "K01915", "ntcA": "K21561"},
    "Phosphorus": {"pstS": "K02040", "phoA": "K01077", "phoD": "K01113", "phnD": "K02044", "phnJ": "K06163",
                   "phoB": "K07657", "ppk": "K00937"},
    "Iron": {"afuA/futA": "K02012", "fur": "K03711", "tonB": "K03832", "ftnA (ferritin)": "K02217",
             "isiB (flavodoxin)": "K03839", "FTR (eukaryotic Fe)": "K07243"},
    "C1, sulfur, DMSP": {"fdoG": "K00123", "tmm": "K18277", "dmdA (DMSP demethylase)": "K17486",
                         "dddL": "K16953", "soxB": "K17224", "xoxF": "K23995"},
    "Motility / chemotaxis": {"fliC": "K02406", "cheA": "K03407", "mcp": "K03406"},
}


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def ko_reads(path):
    t = pd.read_csv(path, sep="\t", usecols=["ko", "count"])
    return t.assign(ko=t["ko"].str.replace("ko:", "", regex=False)).groupby("ko")["count"].sum()


def ko_rows():
    cache = OUT / "ko_reads_rows.pkl"
    if cache.exists():
        return pd.read_pickle(cache)
    import main_model as mm
    from water_mass_test import features

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    tile_of = d["rows"].drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    info = kc.libraries()
    info = info[info["sample_key"].isin(tile_of.index)]
    per = {}
    for n, (lib, r) in enumerate(info.iterrows()):
        f = kc.STASH / lib / "level_6_genus_ko_counts.tsv.gz"
        if f.exists():
            s = ko_reads(f)
            per[r["sample_key"]] = per[r["sample_key"]].add(s, fill_value=0) if r["sample_key"] in per else s
        if n % 300 == 0:
            print(f"  Bio-GO-SHIP libraries {n:,} / {len(info):,}", flush=True)
    rows = {s: "BGS|" + str(tile_of[s]) for s in per}
    for st, lab in jn.SETS.items():
        smp = pd.read_csv(jn.EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        e = pd.read_csv(jn.EXT / st / "embeddings_sst_l4" / "sample_embeddings.csv")
        e = e[e["is_best"] == 1].drop_duplicates("sample_id").set_index("sample_id")["embedding_row"]
        frac = smp["size_fraction"].astype(str) if "size_fraction" in smp else pd.Series("", index=smp.index)
        for f in (jn.EXT / st / "mapping").glob("*/summary.tsv"):
            m = pd.read_csv(f, sep="\t").iloc[0]
            run, sid = m["run"], m["sample_id"]
            g = jn.EXT / st / "ko_pipeline" / "cov50" / run / "level_6_genus_ko_counts.tsv.gz"
            if sid in smp.index and sid in e.index and g.exists():
                s = ko_reads(g)
                key = f"{lab}::{sid}"
                per[key] = per[key].add(s, fill_value=0) if key in per else s
                rows[key] = f"{lab}|{e[sid]}|{frac.get(sid, '')}"
    S = pd.DataFrame(per).T.fillna(0.0)
    P = S.div(S.sum(1), axis=0)
    R = P.groupby(pd.Series(rows).reindex(P.index).to_numpy()).mean()
    pd.to_pickle(R, cache)
    return R


def main():
    W = pd.read_csv(OUT / "weights_k8.csv", index_col=0)
    R = ko_rows()
    common = W.index.intersection(R.index)
    say(f"rows: weights {len(W):,}, KO rows {len(R):,}, common {len(common):,}; "
        f"by set {W.loc[common, 'set'].value_counts().to_dict()}")  # fmt: skip
    F = W.loc[common, K8].to_numpy()
    Y = R.loc[common]
    Y = Y.loc[:, (Y > 0).mean() >= 0.02]  # KOs seen in >= 2% of rows
    B = np.vstack([nnls(F, Y.iloc[:, j].to_numpy())[0] for j in range(Y.shape[1])]).T  # 8 x KOs
    prof = pd.DataFrame(B / B.sum(1, keepdims=True), index=K8, columns=Y.columns)
    fit = F @ B
    r2 = 1 - ((Y.to_numpy() - fit) ** 2).sum() / ((Y.to_numpy() - Y.to_numpy().mean(0)) ** 2).sum()
    say(f"KOs {Y.shape[1]:,}; unmixing reproduces {r2:.3f} of the KO-share variance across rows (pooled)")

    names = pd.read_csv(REPO / "data/reference/kegg_ko_list.tsv", sep="\t", header=None, names=["ko", "name"]).set_index("ko")["name"]
    short = names.str.split(";").str[0].str.split(",").str[0]
    desc = names.str.split(";").str[1].str.replace(r"\s*\[EC:.*\]", "", regex=True).str.strip()
    brite = pd.read_csv(REPO / "data/reference/kegg_brite_ko00001.csv")
    brite = brite[brite["A"].isin(["Metabolism", "Genetic Information Processing", "Environmental Information Processing",
                                   "Cellular Processes"])]  # fmt: skip
    brite = brite.assign(C=brite["C"].str.replace(r"\s*\[.*\]$", "", regex=True))

    # genus profiles from the joint NMF components
    m, G, _ = oc.joint_model()
    H = m.components_ ** 2
    H = H / H.sum(1, keepdims=True)
    # match refit components to weights_k8 columns by correlation of fractions on the common rows
    Fm = oc.project(m, G.loc[W.index].to_numpy())
    cc = np.corrcoef(Fm.to_numpy().T, W[[f"c{j}" for j in range(1, 9)]].to_numpy().T)[:8, 8:]
    match = cc.argmax(0)
    say("refit components vs weights_k8 states, r: " + ", ".join(f"c{j + 1} {cc[match[j], j]:.3f}" for j in range(8)))
    gen = pd.DataFrame(H[match], index=[f"c{j}" for j in range(1, 9)], columns=list(G.columns)).loc[K8]
    gen.columns = [c.split(";", 1)[1] if ";" in c else c for c in gen.columns]

    def excess(df, floor=1e-9):
        o = (df.sum(0) - df) / (len(df) - 1)
        return df - o, np.log2((df + floor) / (o + floor))

    gx, _ = excess(gen)
    kx, kl = excess(prof, floor=1e-5)  # 10 per million floor, so genes absent elsewhere do not dominate
    pw = brite.drop_duplicates(["ko", "C"])
    pw = pw[pw["ko"].isin(prof.columns)]
    nko = pw.groupby("C").size()
    pmat = pd.DataFrame({c: prof[g].sum(1) for c, g in pw.groupby("C")["ko"]})
    pmat = pmat.loc[:, nko[pmat.columns] >= 5]
    _, pl = excess(pmat)

    rows_g, rows_k, rows_p = [], [], []
    for s in K8:
        say(f"\n=== {s}: {NAME_K8[s]}  (mean fraction: " + ", ".join(
            f"{k} {W.loc[common][W.loc[common, 'set'] == k][s].mean():.3f}" for k in ["Bio-GO-SHIP", "Tara Pacific", "EMO BON", "JGI"]) + ")")
        top = gen.loc[s].sort_values(ascending=False).head(10)
        say("genera by share: " + "; ".join(f"{g} {100 * v:.1f}%" for g, v in top.items()))
        tx = gx.loc[s].sort_values(ascending=False).head(10)
        say("genera by excess share: " + "; ".join(f"{g} +{100 * v:.1f}" for g, v in tx.items()))
        for g, v in top.items():
            rows_g.append({"state": s, "name": NAME_K8[s], "genus": g, "share": v, "excess": gx.loc[s, g], "rank": "share"})
        tk = prof.loc[s].sort_values(ascending=False).head(15)
        say("KOs by share (per mille): " + "; ".join(f"{short.get(k, k)} {1000 * v:.1f}" for k, v in tk.items()))
        ok = prof.loc[s] >= 1e-4
        ek = kl.loc[s][ok].sort_values(ascending=False).head(25)
        say("most enriched KOs (log2 vs other states, share per million): " + "; ".join(
            f"{short.get(k, k)} ({desc.get(k, '')[:38]}) {v:+.1f} [{1e6 * prof.loc[s, k]:.0f}]" for k, v in ek.items()))
        for k in prof.columns[ok]:
            rows_k.append({"state": s, "ko": k, "gene": short.get(k, ""), "share": prof.loc[s, k], "log2_enrichment": kl.loc[s, k]})
        ep = pl.loc[s][pmat.loc[s] >= 2e-4].sort_values(ascending=False).head(12)
        say("most enriched pathways (log2, share per mille): " + "; ".join(f"{c} {v:+.2f} [{1000 * pmat.loc[s, c]:.1f}]" for c, v in ep.items()))
        dp = pl.loc[s][pmat.loc[s] >= 2e-4].sort_values().head(6)
        say("most depleted pathways: " + "; ".join(f"{c} {v:+.2f}" for c, v in dp.items()))
        for c in pmat.columns:
            rows_p.append({"state": s, "pathway": c, "share": pmat.loc[s, c], "log2_enrichment": pl.loc[s, c]})

    pan = []
    for grp, genes in PANEL.items():
        for lab, k in genes.items():
            if k in prof.columns:
                pan.append({"group": grp, "gene": lab, "ko": k, **{NAME_K8[s]: 1e6 * prof.loc[s, k] for s in K8}})
    pan = pd.DataFrame(pan)
    say("\n=== marker panel, reads per million KO reads (state profiles)")
    pd.set_option("display.width", 260)
    say(pan.set_index(["group", "gene"]).drop(columns="ko").rename(columns={NAME_K8[s]: f"{i + 1}" for i, s in enumerate(K8)}).round(0).astype(int).to_string())

    pd.DataFrame(rows_g).round(5).to_csv(OUT / "state_functions_genus.csv", index=False)
    pd.DataFrame(rows_k).round(8).to_csv(OUT / "state_functions_ko.csv", index=False)
    pd.DataFrame(rows_p).round(7).to_csv(OUT / "state_functions_pathway.csv", index=False)
    pan.round(1).to_csv(OUT / "state_functions_panel.csv", index=False)
    (OUT / "state_functions.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
