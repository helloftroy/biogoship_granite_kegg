#!/usr/bin/env python3
"""R90: transfer test. Models fitted on all 13 Bio-GO-SHIP cruises, applied to EMO BON, JGI and Tara Pacific tiles.

Training (Bio-GO-SHIP, main-model setup): 1,215 tiles; targets with the technical part removed in-sample (platform +
read-pair spline); Granite embeddings -> StandardScaler + PCA (fitted on Bio-GO-SHIP) -> 32 PCs; ridge, penalty per
column by leave-cruise-out over the 13 cruises ("cv").
Targets:
  KO        3,933 KO CLRs (data/targets/ko_clr.csv; external: data/external/targets/<set>_ko_clr_cov50.csv)
  C         log(eukaryote / prokaryote KO-read share) (R68)
  states    the five Hellinger NMF-5 state fractions (R85). External observed fractions: genus shares (cov50) projected
            onto the Bio-GO-SHIP all-tile states (refit, checked against R85)
KO routes: direct (Granite -> KO); state route (Granite -> 5 state fractions -> OLS map fitted on Bio-GO-SHIP);
state oracle (the external tile's observed state fractions -> the same map).
External tiles: each kept sample's best fixed Sentinel-3 tile (sample_embeddings.csv is_best == 1); samples sharing a
tile and filter fraction are averaged (EMO BON's 0.2-3 and 3-200 um fractions of one water sample stay separate rows).

Technical shift vs skill. Per set and column, the mean squared error splits exactly (population moments) into
  level    (mean observed - mean predicted)^2          the set-wide offset: technical (library prep, depth, mapping,
                                                       instrument) plus any real mean difference
  spread   (SD predicted - SD observed)^2
  pattern  2 SD_pred SD_obs (1 - r)                    skill in ordering the tiles
Reported: R2 against the set's own mean (raw), R2 after removing each column's set-wide offset (centred), pooled over
columns; median r; shares of level / spread / pattern in the summed MSE; the same within sections (station / island /
study centred). EMO BON split by filter fraction (0.2-3 vs 3-200 um).
Offset diagnostics: per KO offset against log mean reference gene length (R44 ko_gc.csv), and the offset with coverage-0
targets (cov0 CLR) against coverage 50.
Bio-GO-SHIP reference: the held-out (leave-cruise-out) numbers of the main model, same statistics.

Outputs: data/results/external_transfer/{scores.csv, per_ko.csv, predictions_<set>.npz, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/external_transfer.py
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
from ko_community_nmf import nmf_fit, norm  # noqa: E402
from water_mass_test import features  # noqa: E402

EXT = REPO / "data" / "external"
OUT = REPO / "data" / "results" / "external_transfer"
SETS = {"emo_bon": "EMO BON", "jgi_flinkstrom": "JGI", "tara_pacific": "Tara Pacific"}
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def sqrt_shares(G):
    p = np.exp(G - G.max(1, keepdims=True))
    return np.sqrt(p / p.sum(1, keepdims=True))


def stats(o, p, groups=None):
    """Pooled statistics over columns. o, p: tiles x columns."""
    if groups is not None:  # centre within groups
        o = o - pd.DataFrame(o).groupby(groups).transform("mean").to_numpy()
        p = p - pd.DataFrame(p).groupby(groups).transform("mean").to_numpy()
    mo, mp = o.mean(0), p.mean(0)
    so, sp = o.std(0), p.std(0)
    r = ((o - mo) * (p - mp)).mean(0) / np.maximum(so * sp, 1e-12)
    level, spread, pattern = (mo - mp) ** 2, (sp - so) ** 2, 2 * sp * so * (1 - r)
    mse = level + spread + pattern
    ss = (so**2).sum()
    oc, pc = o - mo, p - mp
    return {"r2_raw": 1 - mse.sum() / ss, "r2_centred": 1 - ((oc - pc) ** 2).mean(0).sum() / ss, "r_median": np.median(r),
            "r_pooled_mean": np.mean(r), "share_level": level.sum() / mse.sum(), "share_spread": spread.sum() / mse.sum(),
            "share_pattern": pattern.sum() / mse.sum(), "r": r, "offset": mo - mp, "r2_col": 1 - mse / np.maximum(so**2, 1e-12)}  # fmt: skip


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, ya, cr, emb = d["kos"], d["ya"], d["cr"], d["emb"]
    dc = mm.setup("C", fs, ks)
    mm.TARGETS["genus_comp"] = REPO / "data" / "results" / "ko_composition" / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    for x in (dc, dg):
        assert (x["unit"].index == d["unit"].index).all()
    genera = dg["kos"]
    model, W = nmf_fit(sqrt_shares(dg["ya"]), 5, "hel")
    Wb, _ = norm(W, model.components_)
    ref = pd.read_csv(REPO / "data/results/ko_composition/nmf/nmf_weights_hel_k5.csv", index_col="tile_key")[[f"c{i}_all" for i in range(1, 6)]]
    assert np.abs(Wb - ref.to_numpy()).max() < 1e-3
    # Bio-GO-SHIP features and fits on all tiles
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    Y = {"KO": ya, "C": dc["ya"], "states": Wb}
    A = np.hstack([np.ones((len(Wb), 1)), Wb])
    beta_map, *_ = np.linalg.lstsq(A, ya, rcond=None)  # state fractions -> KO (Bio-GO-SHIP)
    # Bio-GO-SHIP held-out reference (leave-cruise-out)
    ref_pred = {"KO": np.load(mm.OUT / "predictions_clr_all_granite_cv.npz")["predicted"].astype(float)}
    pc_, _ = mm.loco(dc, dc["ya"], [("granite", "cv")])
    ref_pred["C"] = pc_[("granite", "cv")]
    pw, _ = mm.loco(d, Wb, [("granite", "cv")])
    ref_pred["states"] = pw[("granite", "cv")]
    rows, per_ko = [], pd.DataFrame(index=pd.Index(kos, name="ko"))
    for t in ("KO", "C", "states"):
        s = stats(Y[t], ref_pred[t])
        sw = stats(Y[t], ref_pred[t], cr)
        rows.append({"set": "Bio-GO-SHIP (held-out cruise)", "subset": "all", "target": t, "route": "direct", "tiles": len(ya),
                     **{k: v for k, v in s.items() if np.isscalar(v)}, "r2_within_section": stats(Y[t], ref_pred[t], cr)["r2_raw"],
                     "r_within_section_median": sw["r_median"]})  # fmt: skip
        if t == "KO":
            per_ko["bgs_r2"], per_ko["bgs_r"] = s["r2_col"], s["r"]
    # fits on all Bio-GO-SHIP tiles, penalty by leave-cruise-out
    pen = {t: mm.ridge(xb, Y[t], xb[:2], "cv", cr)[1] for t in Y}
    say("penalties chosen (log10 median): " + ", ".join(f"{t} {np.median(np.log10(v)):.2f}" for t, v in pen.items()))
    gl = pd.read_csv(REPO / "transfer/results/ko_gc/ko_gc.csv", index_col="ko")["length_mean"].reindex(kos)
    dom = pd.read_csv(REPO / "data/results/ko_domain/ko_domain_reads.csv", index_col="ko")["euk_read_share"].reindex(kos)
    per_ko["domain"] = np.select([dom > 0.9, dom <= 0.1], ["eukaryotic", "prokaryotic"], "mixed")
    per_ko["log_length"] = np.log10(gl)
    for st, lab in SETS.items():
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        e = pd.read_csv(EXT / st / "embeddings_sst_l4" / "sample_embeddings.csv")
        e = e[(e["is_best"] == 1) & e["sample_id"].isin(smp.index)].drop_duplicates("sample_id").set_index("sample_id")
        smp = smp.loc[smp.index.intersection(e.index)]
        smp["embedding_row"] = e.loc[smp.index, "embedding_row"]
        E = np.load(EXT / st / "embeddings_sst_l4" / "tile_embeddings.npy")
        ko50 = pd.read_csv(EXT / "targets" / f"{st}_ko_clr_cov50.csv", index_col="sample_key")[kos]
        ko0 = pd.read_csv(EXT / "targets" / f"{st}_ko_clr_cov0.csv", index_col="sample_key")[kos]
        gen = pd.read_csv(EXT / "targets" / f"{st}_genus_clr_cov50.csv", index_col="sample_key")[genera]
        smp = smp.loc[smp.index.intersection(ko50.index).intersection(ko0.index)]
        frac = smp["size_fraction"].astype(str) if "size_fraction" in smp else pd.Series("", index=smp.index)
        grp = smp["embedding_row"].astype(str) + "|" + frac  # filter fractions of one water sample stay separate
        tile = lambda df: df.loc[smp.index].groupby(grp).mean()  # noqa: E731
        T = {"KO": tile(ko50), "KO_cov0": tile(ko0), "C": tile(smp[["C"]]), "genus": tile(gen)}
        rows_t = T["KO"].index.str.split("|").str[0].astype(int).to_numpy()
        meta = smp.groupby(grp).agg(section=("section", "first"), **({"size_fraction": ("size_fraction", "first")} if "size_fraction" in smp else {}))
        x = feat(E[rows_t])
        Wx, _ = norm(model.transform(sqrt_shares(T["genus"].to_numpy())), model.components_)
        obs = {"KO": T["KO"].to_numpy(), "C": T["C"].to_numpy(), "states": Wx}
        pred = {t: mm.ridge(xb, Y[t], x, "cv", cr)[0] for t in Y}
        pr_route = np.hstack([np.ones((len(x), 1)), pred["states"]]) @ beta_map
        pr_oracle = np.hstack([np.ones((len(x), 1)), Wx]) @ beta_map
        np.savez_compressed(OUT / f"predictions_{st}.npz", tiles=rows_t, sections=meta["section"].to_numpy(), ko=np.array(kos),
                            ko_obs=obs["KO"], ko_direct=pred["KO"], ko_route=pr_route, ko_oracle=pr_oracle, ko_obs_cov0=T["KO_cov0"].to_numpy(),
                            c_obs=obs["C"], c_pred=pred["C"], states_obs=Wx, states_pred=pred["states"])  # fmt: skip
        subsets = [("all", np.ones(len(x), bool))]
        if "size_fraction" in meta and meta["size_fraction"].nunique() > 1:
            subsets += [(f"filter {f}", (meta["size_fraction"] == f).to_numpy()) for f in ["0.2-3", "3-200"] if (meta["size_fraction"] == f).sum() >= 10]
        sec = meta["section"].to_numpy()
        for sub, m in subsets:
            for t, o_, p_, route in [("KO", obs["KO"], pred["KO"], "direct"), ("KO", obs["KO"], pr_route, "state route"),
                                     ("KO", obs["KO"], pr_oracle, "state oracle"), ("C", obs["C"], pred["C"], "direct"),
                                     ("states", obs["states"], pred["states"], "direct")]:  # fmt: skip
                s = stats(o_[m], p_[m])
                multi = pd.Series(sec[m]).map(pd.Series(sec[m]).value_counts()).to_numpy() >= 3
                sw = stats(o_[m][multi], p_[m][multi], sec[m][multi]) if multi.sum() >= 10 else None
                rows.append({"set": lab, "subset": sub, "target": t, "route": route, "tiles": int(m.sum()),
                             **{k: v for k, v in s.items() if np.isscalar(v)},
                             "r2_within_section": sw["r2_raw"] if sw else np.nan, "r_within_section_median": sw["r_median"] if sw else np.nan,
                             "tiles_within_section": int(multi.sum())})  # fmt: skip
                if t == "KO" and route == "direct" and sub == "all":
                    per_ko[f"{st}_r2"], per_ko[f"{st}_r"], per_ko[f"{st}_offset"] = s["r2_col"], s["r"], s["offset"]
                    s0 = stats(T["KO_cov0"].to_numpy()[m], p_[m])
                    per_ko[f"{st}_offset_cov0"] = s0["offset"]
                if t == "states" and sub == "all":
                    say(f"{lab}: state r " + ", ".join(f"c{i + 1} {v:+.2f}" for i, v in enumerate(s["r"])) + "; offsets "
                        + ", ".join(f"{v:+.3f}" for v in s["offset"]))  # fmt: skip
                if t == "C" and sub == "all":
                    say(f"{lab}: C r {s['r'][0]:.3f}, offset {s['offset'][0]:+.3f}, SD obs {o_[m].std():.2f} pred {p_[m].std():.2f}")
        say(f"{lab}: tiles {len(x)} (samples {len(smp)}); sections {meta['section'].nunique()}; offset vs log gene length r "
            f"{np.corrcoef(per_ko[f'{st}_offset'], per_ko['log_length'])[0, 1]:.3f}; cov0 offset vs log length r "
            f"{np.corrcoef(per_ko[f'{st}_offset_cov0'], per_ko['log_length'])[0, 1]:.3f}; |offset| median cov50 "
            f"{per_ko[f'{st}_offset'].abs().median():.3f}, cov0 {per_ko[f'{st}_offset_cov0'].abs().median():.3f}")  # fmt: skip
    t = pd.DataFrame(rows)
    t.round(4).to_csv(OUT / "scores.csv", index=False)
    per_ko.round(4).to_csv(OUT / "per_ko.csv")
    pd.set_option("display.width", 250)
    say("\n" + t[["set", "subset", "target", "route", "tiles", "r2_raw", "r2_centred", "r_median", "share_level", "share_spread",
                  "share_pattern", "r2_within_section", "r_within_section_median"]].round(3).to_string(index=False))  # fmt: skip
    say("\nper-KO r (direct), median by domain: " + "; ".join(
        f"{lab}: " + ", ".join(f"{g} {per_ko.loc[per_ko['domain'] == g, f'{st}_r'].median():.3f}" for g in ["eukaryotic", "mixed", "prokaryotic"])
        for st, lab in SETS.items()))  # fmt: skip
    say("per-KO r external vs Bio-GO-SHIP held-out r: " + ", ".join(f"{lab} {np.corrcoef(per_ko[f'{st}_r'], per_ko['bgs_r'])[0, 1]:.3f}" for st, lab in SETS.items()))
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
