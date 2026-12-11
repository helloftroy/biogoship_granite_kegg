#!/usr/bin/env python3
"""R99 results: do the external offsets shrink when external reads are made to look like Bio-GO-SHIP reads?

Runs: the 80 of data/external/harmonize/plan.tsv (Tara 30, EMO BON 0.2-3 um 30, JGI Monterey Bay 20) minus the 6
made from malformed subsampled files (MALFORMED, R125): 74. Per run, four
versions, all mapped and counted with the unchanged pipeline:
  original  first 20 M pairs (data/external/<set>/)
  d         first n_d pairs (Bio-GO-SHIP median KO counts at the run's own yield)
  p         first 9.67 M pairs
  dl        as p, pairs truncated to Bio-GO-SHIP post-trim lengths
Per run and version: read pairs after trimming, KO counts (cov50), KO counts per pair, mapped share; joint k = 8
state fractions (genus shares projected on the R93 joint model, as offset_causes.project); KO CLR over the 3,933
target KOs (proportions of all KO counts, pseudocount 0.5 / total, as external_targets.py).

Offsets (R95 / R98 definition, on these runs): mean over runs of (observed - Granite-predicted for the run's tile row).
The prediction is the same for every version, so the version changes the offset only through the observation.
Share removed = 1 - sum(offset_version^2) / sum(offset_original^2), over the 8 states (and the 5 Bio-GO-SHIP states)
and over the 3,933 KOs.

Outputs: data/results/harmonize/{runs.csv, state_offsets.csv, ko_offsets.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/harmonize_results.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import joint_nmf as jn  # noqa: E402
import main_model as mm  # noqa: E402
import offset_causes as oc  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "harmonize"
VERSIONS = {"original": None, "d": "harmonize_d", "p": "harmonize_p", "dl": "harmonize_dl"}
SETNAME = {"tara_pacific": "Tara Pacific", "emo_bon": "EMO BON 0.2-3", "jgi_flinkstrom": "Monterey Bay"}
LAB = {"tara_pacific": "Tara Pacific", "emo_bon": "EMO BON", "jgi_flinkstrom": "JGI"}
ORDER = oc.ORDER
NAMES = oc.NAMES
# R125: these 6 runs' original subsampled FASTQ was malformed, so all their harmonized versions were cut from a
# truncated file; dropped (RESULTS.md R101 note, 2026-12-11) rather than redone
MALFORMED = {"ERR11733637", "ERR11733796", "ERR14888679", "ERR14888973", "SRR8360548", "SRR8361104"}
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def ko_counts(path):
    t = pd.read_csv(path, sep="\t", usecols=["ko", "count"])
    return t.assign(ko=t["ko"].str.replace("ko:", "", regex=False)).groupby("ko")["count"].sum()


def share_removed(o, v):
    return 1 - (v**2).sum() / (o**2).sum()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)
    plan = pd.read_csv(EXT / "harmonize" / "plan.tsv", sep="\t")
    plan = plan[~plan["run"].isin(MALFORMED)].reset_index(drop=True)  # cut versions made from malformed files
    say(f"runs: {len(plan)} (dropped {len(MALFORMED)} made from malformed subsampled files, R125)")
    m8, G, cols = oc.joint_model()
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, emb, cr = d["kos"], d["emb"], d["cr"]
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    Y = {"KO": d["ya"], "states": W8.loc[[f"BGS|{t}" for t in d["unit"].index]].to_numpy()}
    pen = {t: mm.ridge(xb, Y[t], xb[:2], "cv", cr)[1] for t in Y}

    # Granite prediction per tile row, and each planned sample's row
    pred_states, pred_ko, row_of = {}, {}, {}
    for st in SETNAME:
        D = fs.load_set(st, LAB[st], kos, feat, W8)
        ps = fs.wridge(xb, Y["states"], D["x"], pen["states"])
        pk = fs.wridge(xb, Y["KO"], D["x"], pen["KO"])
        rows = (D["meta"]["date"] + "|" + D["meta"]["fraction"]).to_numpy()
        for i, r in enumerate(rows):
            pred_states[(st, r)] = ps[i]
            pred_ko[(st, r)] = pk[i]
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        e = pd.read_csv(EXT / st / "embeddings_sst_l4" / "sample_embeddings.csv")
        e = e[e["is_best"] == 1].drop_duplicates("sample_id").set_index("sample_id")["embedding_row"]
        frac = smp["size_fraction"].astype(str) if "size_fraction" in smp else pd.Series("nan", index=smp.index)
        for s in plan.loc[plan["set"] == st, "sample_id"]:
            row_of[s] = f"{e[s]}|{frac[s]}"

    recs, states, clr = [], {}, {}
    for _, p in plan.iterrows():
        st, run, sid = p["set"], p["run"], p["sample_id"]
        for v, dirn in VERSIONS.items():
            base = EXT / (dirn or st)
            summ = pd.read_csv(base / "mapping" / run / "summary.tsv", sep="\t").iloc[0]
            kdir = base / "ko_pipeline" / "cov50" / run
            c = ko_counts(kdir / "level_1_domain_ko_counts.tsv.gz")
            tot = c.sum()
            P = c.reindex(kos).fillna(0.0) / tot
            lg = np.log(P.to_numpy() + 0.5 / tot)
            clr[(run, v)] = lg - lg.mean()
            g = jn.genus_reads(kdir / "level_6_genus_ko_counts.tsv.gz")
            g = g / g.sum()
            gx = g.reindex(cols).fillna(0.0)
            row = np.append(gx.to_numpy(), g.drop(cols, errors="ignore").sum())
            states[(run, v)] = oc.project(m8, row[None, :]).iloc[0][ORDER].to_numpy()
            recs.append({"set": st, "run": run, "sample_id": sid, "version": v, "pairs_after_trim": summ["pairs_after_trim"],
                         "pairs_in": summ["pairs_in"], "mapped_share": summ["primary_mapped"] / summ["primary_reads"],
                         "ko_counts": tot, "ko_per_pair": tot / summ["pairs_after_trim"],
                         **{f"state_{k}": x for k, x in zip(ORDER, states[(run, v)])}})  # fmt: skip
    R = pd.DataFrame(recs)
    R.round(5).to_csv(OUT / "runs.csv", index=False)

    # check: the original projection against the fitted joint weights of the sample's row (single-sample rows agree)
    chk = []
    for _, p in plan.iterrows():
        key = f"{LAB[p['set']]}|{row_of[p['sample_id']]}"
        if key in W8.index:
            chk.append(np.corrcoef(states[(p["run"], "original")], W8.loc[key, ORDER].to_numpy())[0, 1])
    say(f"check: original-run projection vs fitted joint weights of its row, r median {np.median(chk):.3f} (n {len(chk)})")

    bgs_ko = 3.42e6
    say("\nreads and yield per set and version (medians over runs):")
    T = R.groupby(["set", "version"], sort=False).agg(pairs_M=("pairs_after_trim", lambda x: x.median() / 1e6),
                                                       ko_counts_M=("ko_counts", lambda x: x.median() / 1e6),
                                                       ko_per_pair=("ko_per_pair", "median"), mapped_share=("mapped_share", "median"))  # fmt: skip
    T = T.rename(index=SETNAME)
    say(T.round(3).to_string())
    say(f"(Bio-GO-SHIP tile medians: 9.67 M pairs after trimming, {bgs_ko / 1e6:.2f} M KO counts, i.e. "
        f"{bgs_ko / 9.67e6:.3f} KO counts per pair)")

    # offsets
    srows, krows, ko_off = [], [], {}
    for st, nm in SETNAME.items():
        P = plan[plan["set"] == st]
        pr_s = np.array([pred_states[(st, row_of[s])] for s in P["sample_id"]])[:, [int(c[1:]) - 1 for c in ORDER]]
        pr_k = np.array([pred_ko[(st, row_of[s])] for s in P["sample_id"]])
        off_s = {v: (np.array([states[(r, v)] for r in P["run"]]) - pr_s).mean(0) for v in VERSIONS}
        off_k = {v: (np.array([clr[(r, v)] for r in P["run"]]) - pr_k).mean(0) for v in VERSIONS}
        for v in VERSIONS:
            srows.append({"dataset": nm, "version": v, **dict(zip(ORDER, off_s[v])),
                          "removed_8": share_removed(off_s["original"], off_s[v]),
                          "removed_5": share_removed(off_s["original"][:5], off_s[v][:5]),
                          "removed_ko": share_removed(off_k["original"], off_k[v]),
                          "r_ko_with_original": np.corrcoef(off_k["original"], off_k[v])[0, 1],
                          "rms_ko": np.sqrt((off_k[v] ** 2).mean())})  # fmt: skip
            ko_off[f"{st}_{v}"] = off_k[v]
        # within-run change against between-run spread, per state
        sd = np.array([states[(r, "original")] for r in P["run"]]).std(0)
        for v in ["p", "dl", "d"]:
            dS = np.array([states[(r, v)] - states[(r, "original")] for r in P["run"]])
            dK = np.array([clr[(r, v)] - clr[(r, "original")] for r in P["run"]])
            krows.append({"dataset": nm, "version": v, "mean_abs_state_change": np.abs(dS).mean(),
                          "state_change_over_between_run_sd": (np.abs(dS).mean(0) / sd).mean(),
                          "ko_change_rms": np.sqrt((dK**2).mean()),
                          "ko_change_systematic_rms": np.sqrt((dK.mean(0) ** 2).mean())})  # fmt: skip
    S = pd.DataFrame(srows)
    S.round(4).to_csv(OUT / "state_offsets.csv", index=False)
    pd.DataFrame(ko_off, index=kos).round(4).rename_axis("ko").to_csv(OUT / "ko_offsets.csv")
    say("\nstate offsets (observed - Granite-predicted mean fraction, these runs) and share of the original offset removed:")
    say(S.set_index(["dataset", "version"]).rename(columns=NAMES).round(3).to_string())
    C = pd.DataFrame(krows)
    C.round(4).to_csv(OUT / "run_changes.csv", index=False)
    say("\nwithin-run change from the original (state: mean |change| of fraction; relative to the between-run SD, mean over "
        "states; KO: RMS CLR change, and RMS of its mean over runs = the systematic part):")
    say(C.set_index(["dataset", "version"]).round(4).to_string())
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
