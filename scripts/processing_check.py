#!/usr/bin/env python3
"""R96: processing check. 16 Bio-GO-SHIP libraries (R92 selection) re-run through our Morrill pipeline (20 M-pair
subsample, trimming, mapping, counting, as the external sets) against the Bio-GO-SHIP team's counts for the same
libraries (stash data/targets/taxa/ko_by_taxon/<library>, coverage 50; cov0 from data/targets/cov0_stash where present).

Per library, ours vs team:
  reads: pairs in (after our subsample) vs ENA read count; KO counts total (cov50, cov0)
  KO: CLR over the 3,933 target KOs (as build_ko_targets: proportions, pseudocount 0.5 / total); r and SD of the
      difference; mean difference over libraries = the processing offset vector
  genus: shares on the joint genus space of R93 (184 genera + other); Hellinger distance ours-team
  states: the joint k = 8 fractions (R93 model, refit; both projected with the same model)
Scale references: Hellinger distance between each library's team composition and its nearest other Bio-GO-SHIP tile
(same cruise), and the R95 external state offsets (mean observed - mean predicted per dataset).
Offset comparison: the processing KO offset against R91's external offsets (offsets.csv: per set direct and oracle) and
the Bio-GO-SHIP depth / platform effects.
Strata: small (<= 18 M pairs, whole library) vs large (>= 30 M, cut to 20 M).

Outputs: data/results/processing_check/{libraries.csv, ko_offset.csv, states.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/processing_check.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import joint_nmf as jn  # noqa: E402
import ko_carrier as kc  # noqa: E402
from external_targets import ko_counts  # noqa: E402

CHK = REPO / "data" / "external" / "biogoship_check"
COV0 = REPO / "data" / "targets" / "cov0_stash"
OUT = REPO / "data" / "results" / "processing_check"
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def clr(counts, kos):
    tot = counts.sum()
    p = (counts / tot).reindex(kos).fillna(0.0).to_numpy()
    lg = np.log(p + 0.5 / tot)
    return lg - lg.mean()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    kos = pd.read_csv(REPO / "data" / "targets" / "ko_clr.csv", nrows=0).columns.drop("sample_key").tolist()
    smp = pd.read_csv(CHK / "samples.csv").set_index("library")
    runs = pd.read_csv(CHK / "reads" / "runs.csv").set_index("sample_id")
    # joint k = 8 model
    b = jn.build_rows()
    sh, dset = b["shares"], b["set"]
    keep = np.zeros(sh.shape[1], bool)
    for nm in ["Bio-GO-SHIP", "EMO BON", "JGI", "Tara Pacific"]:
        keep |= ((sh[dset == nm] >= 1e-3).mean(0) >= 0.25).to_numpy()
    cols = sh.columns[keep]
    G = sh[cols].copy()
    G["other"] = sh.drop(columns=cols).sum(1)
    m8, _ = jn.fit(np.sqrt(G.to_numpy()), 8)

    def genus_vec(path):
        s = jn.genus_reads(path)
        v = s.reindex(cols).fillna(0.0)
        v["other"] = s.drop(index=s.index.intersection(cols)).sum()
        return v / v.sum()

    def states(v):
        x = np.sqrt(v.to_numpy())[None]
        W = m8.transform(x)
        F, _ = jn.fractions(W, m8.components_)
        return F[0], float(((x - W @ m8.components_) ** 2).sum())

    Xb = np.sqrt(G[dset == "Bio-GO-SHIP"].to_numpy())
    rows, dko, st_rows = [], {}, []
    for lib, r in smp.iterrows():
        run = runs.loc[lib, "run_accession"]
        ours = CHK / "ko_pipeline" / "cov50" / run
        team = kc.STASH / lib
        o50, t50 = ko_counts(ours / "level_1_domain_ko_counts.tsv.gz"), ko_counts(team / "level_1_domain_ko_counts.tsv.gz")
        o0 = ko_counts(CHK / "ko_pipeline" / "cov0" / run / "level_1_domain_ko_counts.tsv.gz")
        t0f = COV0 / lib / "level_1_domain_ko_counts.tsv.gz"
        t0 = ko_counts(t0f) if t0f.exists() else None
        mp = pd.read_csv(CHK / "mapping" / run / "summary.tsv", sep="\t").iloc[0]
        co, ct = clr(o50, kos), clr(t50, kos)
        dko[lib] = co - ct
        go, gt = genus_vec(ours / "level_6_genus_ko_counts.tsv.gz"), genus_vec(team / "level_6_genus_ko_counts.tsv.gz")
        hel = float(((np.sqrt(go) - np.sqrt(gt)) ** 2).sum())
        # nearest other Bio-GO-SHIP tile to the team composition (scale reference)
        dn = ((Xb - np.sqrt(gt.to_numpy())[None]) ** 2).sum(1)
        dn = np.sort(dn)[1] if np.sort(dn)[0] < 1e-6 else np.sort(dn)[0]
        so, ro = states(go)
        stt, rt = states(gt)
        common = o50.index.intersection(t50.index)
        rows.append({"library": lib, "run": run, "cruise": r["cruise"], "stratum": r["stratum"], "ena_pairs": runs.loc[lib, "read_count"],
                     "pairs_in_ours": mp["pairs_in"], "pairs_after_trim": mp["pairs_after_trim"],
                     "ko_counts_team_cov50": t50.sum(), "ko_counts_ours_cov50": o50.sum(), "ratio_cov50": o50.sum() / t50.sum(),
                     "ko_counts_team_cov0": t0.sum() if t0 is not None else np.nan, "ko_counts_ours_cov0": o0.sum(),
                     "kos_team": len(t50), "kos_ours": len(o50), "kos_both": len(common),
                     "counts_identical_share": float((o50.reindex(common) == t50.reindex(common)).mean()),
                     "clr_r": np.corrcoef(co, ct)[0, 1], "clr_diff_sd": (co - ct).std(), "clr_diff_mean_abs": np.abs(co - ct).mean(),
                     "genus_hellinger": hel, "genus_hellinger_nearest_bgs": dn,
                     "state_l1": np.abs(so - stt).sum(), "state_max_abs": np.abs(so - stt).max(), "resid_ours": ro, "resid_team": rt})  # fmt: skip
        st_rows += [{"library": lib, "stratum": r["stratum"], "source": s, **{f"c{j + 1}": v[j] for j in range(8)}} for s, v in (("ours", so), ("team", stt))]
    L = pd.DataFrame(rows).set_index("library")
    L.round(5).to_csv(OUT / "libraries.csv")
    pd.DataFrame(st_rows).round(5).to_csv(OUT / "states.csv", index=False)
    pd.set_option("display.width", 250)
    say(L[["cruise", "stratum", "ena_pairs", "pairs_in_ours", "ratio_cov50", "counts_identical_share", "clr_r", "clr_diff_sd",
           "genus_hellinger", "genus_hellinger_nearest_bgs", "state_l1", "state_max_abs"]].round(4).to_string())  # fmt: skip
    say("\nmedians by stratum:")
    say(L.groupby("stratum")[["ratio_cov50", "counts_identical_share", "clr_r", "clr_diff_sd", "genus_hellinger", "genus_hellinger_nearest_bgs",
                              "state_l1", "state_max_abs"]].median().round(4).to_string())  # fmt: skip
    S = pd.DataFrame(st_rows)
    dS = S[S.source == "ours"].set_index("library")[[f"c{j}" for j in range(1, 9)]] - S[S.source == "team"].set_index("library")[[f"c{j}" for j in range(1, 9)]]
    say("\nstate fraction difference ours - team, mean (SD) by stratum:")
    for s, g in dS.groupby(L.loc[dS.index, "stratum"]):
        say(f"  {s}: " + ", ".join(f"{c} {g[c].mean():+.4f} ({g[c].std():.4f})" for c in g))
    # KO offset vectors
    D = pd.DataFrame(dko, index=pd.Index(kos, name="ko"))
    off = pd.DataFrame({"processing_all": D.mean(1), "processing_small": D[L.index[L.stratum == "small"]].mean(1),
                        "processing_large": D[L.index[L.stratum == "large"]].mean(1)})  # fmt: skip
    ext = pd.read_csv(REPO / "data" / "results" / "external_transfer" / "offsets.csv", index_col="ko").reindex(kos)
    off = off.join(ext)
    off.round(5).to_csv(OUT / "ko_offset.csv")
    say("\nper-KO offset SD: " + ", ".join(f"{c} {off[c].std():.3f}" for c in off.columns))
    say("\ncorrelation of the processing offset with R91 offsets and Bio-GO-SHIP technical effects:")
    say(off.corr().loc[["processing_all", "processing_small", "processing_large"]].round(3).to_string())
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
