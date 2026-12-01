#!/usr/bin/env python3
"""R98: what causes the set-wide offsets of the external sets? Three candidate technical causes (R97), each turned
into a predicted offset and compared with the observed one.

Observed offset, per dataset and joint state (R93 k = 8 fractions): mean observed - mean Granite-predicted (model on all
Bio-GO-SHIP tiles, no local samples, as R95); EMO BON per filter fraction.

A. Sequencing depth.
   A1 within-library (clean): the R96 processing check, 8 large libraries at full depth (team) and cut to 20 M pairs
      (ours). Slope per state = mean(delta fraction) / mean(delta ln KO counts). Predicted depth offset of a set =
      slope x (median ln KO counts of the set - median of Bio-GO-SHIP tiles).
   A2 across Bio-GO-SHIP tiles (confounded with cruise / biology): fraction ~ NovaSeq-6000 flag + linear ln KO counts,
      with and without the 32 Granite PCs as controls for biology; the depth coefficient times the same depth gap.
   Depth is ln KO counts (cov50) per sample, averaged per tile; read pairs reported alongside.
B. Filter fraction (EMO BON, both fractions of the same water sample: 31 pairs). Genus shares (R93 joint space) of the
   0.2-3 and 3-200 um rows; whole water reconstructed as w * small + (1 - w) * large with w the small fraction's share
   of the pair's DNA (ENA dna concentration; same water volume); all three projected on the k = 8 model.
   Filter effect = fraction(0.2-3) - fraction(whole), mean over pairs: the expected offset of a 0.2-3 um sample (Tara,
   EMO BON 0.2-3) against whole-water training data. 3-200 likewise.
C. Library chemistry (GC; Tn5 tagmentation in Bio-GO-SHIP vs ligation in every external set). Per-KO offsets (R91
   offsets.csv: direct, and 'oracle' = after the tile's own composition) against per-KO GC (R44 ko_gc.csv): Spearman
   rho, partial rho (controlling eukaryote read share and log gene length), share of the offset's variance explained by
   a GC spline; R44's within-Bio-GO-SHIP effects (HiSeq, era, rerun, Protocol A) as reference.
D. Budget of the KO offset vectors: OLS over the 3,933 KOs of each set's offset on the technical vectors (Bio-GO-SHIP
   depth effect, the R96 within-library depth vector, Bio-GO-SHIP platform effect, GC spline); R2 overall and unique
   (drop-one) per term.

Outputs: data/results/offset_causes/{state_offsets.csv, depth_slopes.csv, filter_pairs.csv, gc_tests.csv,
ko_offset_budget.csv, summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/offset_causes.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.preprocessing import SplineTransformer, StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import few_shot_external as fs  # noqa: E402
import joint_nmf as jn  # noqa: E402
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "offset_causes"
EXT = REPO / "data" / "external"
NAMES = {"c4": "Tropical surface", "c5": "Prochlorococcus", "c1": "Oligotrophic gyre", "c3": "?", "c2": "Cold productive",
         "c7": "Coastal Syn/Ostreo", "c6": "European coastal", "c8": "Upwelling Roseobacter"}  # fmt: skip
ORDER = list(NAMES)
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def joint_model():
    b = jn.build_rows()
    sh, dset = b["shares"], b["set"]
    keep = np.zeros(sh.shape[1], bool)
    for nm in ["Bio-GO-SHIP", "EMO BON", "JGI", "Tara Pacific"]:
        keep |= ((sh[dset == nm] >= 1e-3).mean(0) >= 0.25).to_numpy()
    cols = sh.columns[keep]
    G = sh[cols].copy()
    G["other"] = sh.drop(columns=cols).sum(1)
    m, _ = jn.fit(np.sqrt(G.to_numpy()), 8)
    return m, G, cols


def project(m, P):
    W = m.transform(np.sqrt(np.clip(P, 0, None)))
    F, _ = jn.fractions(W, m.components_)
    return pd.DataFrame(F, columns=[f"c{j}" for j in range(1, 9)])


def partial_rho(x, y, Z):
    rx = pd.Series(x).rank().to_numpy()
    ry = pd.Series(y).rank().to_numpy()
    Zr = np.column_stack([np.ones(len(x))] + [pd.Series(z).rank().to_numpy() for z in Z.T])
    ex = rx - Zr @ np.linalg.lstsq(Zr, rx, rcond=None)[0]
    ey = ry - Zr @ np.linalg.lstsq(Zr, ry, rcond=None)[0]
    return np.corrcoef(ex, ey)[0, 1]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)
    m8, G, cols = joint_model()
    W8 = pd.read_csv(REPO / "data" / "results" / "joint_nmf" / "weights_k8.csv", index_col=0)[[f"c{i}" for i in range(1, 9)]]
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    emb, cr = d["emb"], d["cr"]
    Yb = W8.loc[[f"BGS|{t}" for t in d["unit"].index]].to_numpy()
    sc = StandardScaler().fit(emb)
    pca = PCA(n_components=64, random_state=0).fit(sc.transform(emb))
    feat = lambda e: pca.transform(sc.transform(e))[:, :32]  # noqa: E731
    xb = feat(emb)
    pen = mm.ridge(xb, Yb, xb[:2], "cv", cr)[1]
    # Bio-GO-SHIP depth per tile: ln KO counts (sample totals averaged per tile)
    tile_of = d["rows"].drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    lnko_b = np.log(ks["total"].reindex(tile_of.index)).groupby(tile_of.to_numpy()).mean().reindex(d["unit"].index).to_numpy()
    log10pairs_b = d["logtot"]

    # ---- observed state offsets
    obs_rows, depth_of = [], {}
    for st, lab in [("tara_pacific", "Tara Pacific"), ("emo_bon", "EMO BON"), ("jgi_flinkstrom", "JGI")]:
        D = fs.load_set(st, lab, d["kos"], feat, W8)
        p = fs.wridge(xb, Yb, D["x"], pen)
        smp = pd.read_csv(EXT / "targets" / f"{st}_samples.csv", index_col="sample_key")
        meta = D["meta"]
        subsets = {lab: np.ones(len(p), bool)} if st != "jgi_flinkstrom" else {"Monterey Bay": (meta["section"] == "JGI_MontereyBay").to_numpy()}
        if st == "emo_bon":
            subsets = {"EMO BON 0.2-3": (meta["fraction"] == "0.2-3").to_numpy(), "EMO BON 3-200": (meta["fraction"] == "3-200").to_numpy()}
        for nm, k in subsets.items():
            off = D["states"][k].mean(0) - p[k].mean(0)
            obs_rows.append({"dataset": nm, **{f"c{j + 1}": off[j] for j in range(8)}})
            sel = smp if st != "jgi_flinkstrom" else smp[smp["section"] == "JGI_MontereyBay"]
            if st == "emo_bon":
                sel = smp[smp["size_fraction"] == nm.split()[-1]]
            depth_of[nm] = {"ln_ko": np.log(sel["ko_counts_cov50"]).median(), "pairs_M": sel["pairs_after_trim"].median() / 1e6}
    O = pd.DataFrame(obs_rows).set_index("dataset")[ORDER]
    O.round(4).to_csv(OUT / "state_offsets.csv")
    ref_ln = np.median(lnko_b)
    say(f"depth: Bio-GO-SHIP tiles median KO counts {np.exp(ref_ln) / 1e6:.2f} M (read pairs median {10 ** np.median(log10pairs_b) / 1e6:.2f} M); "
        + "; ".join(f"{k} {np.exp(v['ln_ko']) / 1e6:.2f} M KO counts, {v['pairs_M']:.1f} M pairs after trim (gap ln {v['ln_ko'] - ref_ln:+.2f})"
                    for k, v in depth_of.items()))  # fmt: skip
    say("\nobserved state offsets (observed - Granite-predicted mean fraction):")
    say(O.rename(columns=NAMES).round(3).to_string())

    # ---- A1 within-library depth slope (R96)
    L = pd.read_csv(REPO / "data" / "results" / "processing_check" / "libraries.csv", index_col="library")
    S = pd.read_csv(REPO / "data" / "results" / "processing_check" / "states.csv")
    # R96 states used the same refit k = 8 model; component labels c1..c8 identical
    dS = S[S.source == "ours"].set_index("library")[ORDER] - S[S.source == "team"].set_index("library")[ORDER]
    large = L.index[L["stratum"] == "large"]
    dln = np.log(L.loc[large, "ratio_cov50"])
    slope_lib = dS.loc[large].mean() / dln.mean()
    slope_lib_se = (dS.loc[large].div(dln, axis=0)).std() / np.sqrt(len(large))
    # ---- A2 across Bio-GO-SHIP tiles
    plat = d["plat"].astype(float)
    X0 = np.column_stack([np.ones(len(Yb)), plat, lnko_b])
    b0 = np.linalg.lstsq(X0, Yb, rcond=None)[0][2]
    X1 = np.column_stack([X0, xb])
    b1 = np.linalg.lstsq(X1, Yb, rcond=None)[0][2]
    DS = pd.DataFrame({"within_library": slope_lib, "within_library_se": slope_lib_se,
                       "across_tiles": pd.Series(b0, index=[f"c{j}" for j in range(1, 9)])[ORDER],
                       "across_tiles_granite_controlled": pd.Series(b1, index=[f"c{j}" for j in range(1, 9)])[ORDER]})  # fmt: skip
    DS.round(5).to_csv(OUT / "depth_slopes.csv")
    say(f"\nA. depth slope per state (change in fraction per +1 ln KO counts); within-library from {len(large)} large libraries "
        f"(mean delta ln {dln.mean():.3f}):")
    say(DS.rename(index=NAMES).round(4).to_string())
    pred_depth = pd.DataFrame({nm: slope_lib * (v["ln_ko"] - ref_ln) for nm, v in depth_of.items()}).T[ORDER]

    # ---- B filter pairs (EMO BON)
    sh = jn.build_rows()["shares"]
    emo = [r for r in G.index if r.startswith("EMO BON|")]
    rows = pd.Series(emo).str.split("|", expand=True)
    rows.columns = ["set", "date", "frac"]
    rows.index = emo
    smp = pd.read_csv(EXT / "targets" / "emo_bon_samples.csv", index_col="sample_key")
    prot = pd.read_csv(EXT / "protocols" / "sample_protocols.csv", index_col="sample_key")
    conc = pd.to_numeric(prot["dna_conc_ng_ul"].astype(str).str.split().str[0], errors="coerce")
    e = pd.read_csv(EXT / "emo_bon" / "embeddings_sst_l4" / "sample_embeddings.csv")
    e = e[e["is_best"] == 1].drop_duplicates("sample_id").set_index("sample_id")["embedding_row"]
    smp["row"] = "EMO BON|" + e.reindex(smp.index).astype("Int64").astype(str) + "|" + smp["size_fraction"].astype(str)
    conc_row = conc.reindex(smp.index).groupby(smp["row"]).mean()
    pairs = []
    for dt, g in rows.groupby("date"):
        if set(g["frac"]) >= {"0.2-3", "3-200"}:
            rs, rl = g.index[g["frac"] == "0.2-3"][0], g.index[g["frac"] == "3-200"][0]
            cs, cl = conc_row.get(rs, np.nan), conc_row.get(rl, np.nan)
            w = cs / (cs + cl) if np.isfinite(cs) and np.isfinite(cl) else np.nan
            pairs.append({"date_row": dt, "small": rs, "large": rl, "w_small": w})
    Pp = pd.DataFrame(pairs).dropna(subset=["w_small"])
    ps, pl = G.loc[Pp["small"]].to_numpy(), G.loc[Pp["large"]].to_numpy()
    pw = Pp["w_small"].to_numpy()[:, None] * ps + (1 - Pp["w_small"].to_numpy()[:, None]) * pl
    Fs, Fl, Fw = project(m8, ps)[ORDER], project(m8, pl)[ORDER], project(m8, pw)[ORDER]
    filt_small, filt_large = (Fs - Fw).mean(), (Fl - Fw).mean()
    out = pd.concat([Pp.reset_index(drop=True), Fs.add_prefix("small_"), Fl.add_prefix("large_"), Fw.add_prefix("whole_")], axis=1)
    out.round(5).to_csv(OUT / "filter_pairs.csv", index=False)
    say(f"\nB. EMO BON filter pairs: {len(Pp)} water samples with both fractions and DNA concentrations; small-fraction DNA share w "
        f"median {np.median(pw[:, :0].shape) if False else Pp['w_small'].median():.2f} (IQR {Pp['w_small'].quantile(.25):.2f}-{Pp['w_small'].quantile(.75):.2f})")  # fmt: skip
    FT = pd.DataFrame({"0.2-3 minus whole": filt_small, "SE": (Fs - Fw).std() / np.sqrt(len(Fs)), "3-200 minus whole": filt_large,
                       "mean small": Fs.mean(), "mean large": Fl.mean(), "mean whole": Fw.mean()})  # fmt: skip
    say(FT.rename(index=NAMES).round(4).to_string())

    # ---- predicted vs observed (states)
    def explained(o, p):
        return 1 - ((o - p) ** 2).sum() / (o**2).sum()

    comb = []
    for nm in O.index:
        o = O.loc[nm]
        pdp = pred_depth.loc[nm]
        pf = filt_small if ("0.2-3" in nm or nm == "Tara Pacific" or nm == "Monterey Bay") else (filt_large if "3-200" in nm else 0 * filt_small)
        for lab_, p in [("depth", pdp), ("filter", pf), ("depth + filter", pdp + pf)]:
            comb.append({"dataset": nm, "prediction": lab_, "explained_share": explained(o, p), "r": np.corrcoef(o, p)[0, 1],
                         **{c: p[c] for c in ORDER}})  # fmt: skip
        comb.append({"dataset": nm, "prediction": "observed", **{c: o[c] for c in ORDER}})
    CB = pd.DataFrame(comb)
    CB.round(4).to_csv(OUT / "state_offset_predictions.csv", index=False)
    say("\npredicted vs observed state offsets (explained share = 1 - sum (obs - pred)^2 / sum obs^2 over the 8 states; the "
        "Monterey filter is 0.22-5 um, approximated by the 0.2-3 effect):")
    say(CB.set_index(["dataset", "prediction"])[["explained_share", "r"] + ORDER].rename(columns=NAMES).round(3).to_string())
    # without the new states (their offsets are biology the training data lack)
    say("\nsame, on the five Bio-GO-SHIP states only (c4 c5 c1 c3 c2):")
    five = ORDER[:5]
    for nm in O.index:
        o = O.loc[nm, five]
        pf = filt_small if ("0.2-3" in nm or nm in ("Tara Pacific", "Monterey Bay")) else filt_large
        say(f"   {nm}: depth {explained(o, pred_depth.loc[nm, five]):+.3f}, filter {explained(o, pf[five]):+.3f}, "
            f"depth + filter {explained(o, pred_depth.loc[nm, five] + pf[five]):+.3f}")

    # ---- C GC
    off = pd.read_csv(REPO / "data" / "results" / "external_transfer" / "offsets.csv", index_col="ko")
    gc = pd.read_csv(REPO / "transfer" / "results" / "ko_gc" / "ko_gc.csv", index_col="ko").reindex(off.index)
    r44 = pd.read_csv(REPO / "transfer" / "results" / "ko_gc" / "gc_effects.csv", index_col="ko").reindex(off.index)
    proc = pd.read_csv(REPO / "data" / "results" / "processing_check" / "ko_offset.csv", index_col="ko").reindex(off.index)
    Z = np.column_stack([r44["euk_share"].to_numpy(), np.log(gc["length_mean"]).to_numpy()])
    spl = SplineTransformer(n_knots=6, degree=3).fit_transform(gc[["gc_mean"]].to_numpy())
    Xs = np.column_stack([np.ones(len(off)), spl])
    vecs = {**{c: off[c] for c in off.columns}, "processing_depth_cut (R96)": proc["processing_large"],
            **{f"R44 {c}": r44[c] for c in ["hiseq", "era", "rerun", "protocolA"]}}  # fmt: skip
    gct = []
    for nm, v in vecs.items():
        v = v.to_numpy()
        ok = np.isfinite(v) & np.isfinite(Z).all(1) & gc["gc_mean"].notna().to_numpy()
        fit = Xs[ok] @ np.linalg.lstsq(Xs[ok], v[ok], rcond=None)[0]
        gct.append({"vector": nm, "rho_gc": spearmanr(gc["gc_mean"][ok], v[ok])[0], "partial_rho_gc": partial_rho(gc["gc_mean"].to_numpy()[ok], v[ok], Z[ok]),
                    "gc_spline_share": 1 - ((v[ok] - fit) ** 2).sum() / ((v[ok] - v[ok].mean()) ** 2).sum(),
                    "lowest_minus_highest_gc_decile": pd.Series(v[ok]).groupby(pd.qcut(gc["gc_mean"][ok].to_numpy(), 10, labels=False)).mean().pipe(lambda s: s.iloc[0] - s.iloc[-1])})  # fmt: skip
    GT = pd.DataFrame(gct).set_index("vector")
    GT.round(4).to_csv(OUT / "gc_tests.csv")
    say("\nC. per-KO offset vectors against KO GC content:")
    say(GT.round(3).to_string())

    # ---- D budget of KO offsets
    terms = {"BGS depth": off["bgs_depth_high_minus_low"], "within-library depth": proc["processing_large"],
             "BGS platform": off["bgs_platform_6000_minus_X"]}  # fmt: skip
    bud = []
    for st in ["tara_pacific", "emo_bon", "jgi_flinkstrom"]:
        for kind in ["direct", "oracle"]:
            y = off[f"{st}_{kind}"].to_numpy()
            blocks = {k: v.to_numpy()[:, None] for k, v in terms.items()}
            blocks["GC spline"] = spl
            ok = np.isfinite(y) & np.all([np.isfinite(b).all(1) for b in blocks.values()], axis=0)

            def r2(names):
                X = np.column_stack([np.ones(ok.sum())] + [blocks[n][ok] for n in names])
                f = X @ np.linalg.lstsq(X, y[ok], rcond=None)[0]
                return 1 - ((y[ok] - f) ** 2).sum() / ((y[ok] - y[ok].mean()) ** 2).sum()

            full = r2(list(blocks))
            row = {"set": st, "offset": kind, "r2_all": full}
            for n in blocks:
                row[f"alone {n}"] = r2([n])
                row[f"unique {n}"] = full - r2([b for b in blocks if b != n])
            bud.append(row)
    BD = pd.DataFrame(bud)
    BD.round(4).to_csv(OUT / "ko_offset_budget.csv", index=False)
    say("\nD. per-KO offset budget (R2 over 3,933 KOs; alone = that term by itself; unique = drop-one loss):")
    say(BD.round(3).to_string(index=False))
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
