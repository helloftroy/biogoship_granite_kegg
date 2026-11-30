#!/usr/bin/env python3
"""R80: does a KO ride along with taxonomy? Composition-weighted prediction of each KO from its genus carriers.

For KO k and genus g, gene content f_kg = sum_s c_kg(s)/T(s) / sum_s G_g(s)/T(s) over TRAINING cruises only (fold by
fold): the share of genus g's KO reads that are KO k. c_kg = reads of KO k assigned to genus g (cov50 level-6 files),
G_g = all KO reads of genus g, T = all KO reads of the sample (level 2). Genera in >= MIN_PREV of the samples are kept
one by one; the other assigned genera are pooled into one "other genera" carrier. Reads without a genus (placeholders,
see ko_carrier.taxkey) are not modelled: they are the residual term, reported per KO as coverage.

The taxonomy route predicts the KO's share among genus-assigned reads, q_k = sum_g f_kg pi_g with pi_g = genus share of
assigned reads; as a CLR over the 3,933 KOs, averaged over the samples of a tile like the targets, technical part
removed in-sample as for the targets (platform + read-pair spline). Two versions:
  oracle   pi observed in the held-out tile (how much of the KO taxonomy could explain if the community were known)
  granite  pi predicted by Granite: genus CLR (kept genera + other) fitted as the main model (32 PCs, cv penalty,
           cruise held out), turned into shares
Both are mapped to the KO target with one linear calibration per KO (intercept + slope), fitted on the training tiles
with the observed composition, then applied to the held-out tile. Scored against the main model's adjusted KO CLR
(held-out R2 pooled over the 13 folds) and against the within-tile ceiling (main_model/ko_ceiling.csv).
Granite direct = the main model (predictions_clr_all_granite_cv.npz).

Outputs: data/results/ko_composition/{ko_composition.csv, summary.txt, genus_clr_samples.csv}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/ko_composition.py   (then --figure for the figure only)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import ko_carrier as kc  # noqa: E402
import main_model as mm  # noqa: E402
from domain_split_models import NOVASEQ_6000  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "ko_composition"
MIN_PREV = 0.5
LEVEL = 6
if "--level" in sys.argv:  # R81: --level 7 (species) -> data/results/ko_composition/level7/
    LEVEL = int(sys.argv[sys.argv.index("--level") + 1])
    if LEVEL != 6:
        OUT = OUT / f"level{LEVEL}"
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def read_lib(lib):
    f6 = kc.STASH / lib / f"{kc.LEVELFILE[LEVEL]}_ko_counts.tsv.gz"
    t = pd.read_csv(f6, sep="\t", usecols=["taxon", "ko", "count"])
    t["ko"] = t["ko"].str.replace("ko:", "", regex=False)
    t["g"] = kc.taxkey(t["taxon"], LEVEL)
    t2 = pd.read_csv(kc.STASH / lib / "level_2_phylum_division_ko_counts.tsv.gz", sep="\t", usecols=["ko", "count"])
    t2["ko"] = t2["ko"].str.replace("ko:", "", regex=False)
    return t, t2


def build(d, kos):
    info = kc.libraries()
    samp_cr = d["rows"].set_index("sample_id")["tile_key"].map(pd.Series(d["cr"], index=d["unit"].index))
    samp_cr = samp_cr[~samp_cr.index.duplicated()]
    info = info[info["sample_key"].isin(samp_cr.index)]
    # genus prevalence from every 4th library
    prev = {}
    sub = info.iloc[::4]
    for lib in sub.index:
        t, _ = read_lib(lib)
        for g in t.loc[t["g"] != "unassigned", "g"].unique():
            prev[g] = prev.get(g, 0) + 1
    prev = pd.Series(prev) / len(sub)
    genera = sorted(prev[prev >= MIN_PREV].index) + ["other"]
    gi = {g: i for i, g in enumerate(genera)}
    ki = {k: i for i, k in enumerate(kos)}
    say(f"libraries {len(info):,} of {info['sample_key'].nunique():,} samples; genera seen {len(prev):,}; kept (>= {MIN_PREV:.0%} "
        f"of {len(sub)} libraries) {len(genera) - 1} + other")  # fmt: skip
    cruises = sorted(samp_cr.unique())
    ci = {c: i for i, c in enumerate(cruises)}
    S = np.zeros((len(cruises), len(kos), len(genera)), np.float32)  # sum over samples of c_kg / T
    D = np.zeros((len(cruises), len(genera)), np.float64)  # sum over samples of G_g / T
    samples = sorted(info["sample_key"].unique())
    si = {s: i for i, s in enumerate(samples)}
    G = np.zeros((len(samples), len(genera)))  # genus reads (all KOs), per sample
    A = np.zeros((len(samples), len(kos)))  # genus-assigned reads per KO
    T2 = np.zeros((len(samples), len(kos)))  # all reads per KO (level 2)
    Ttot = np.zeros(len(samples))
    for n, (lib, r) in enumerate(info.iterrows()):
        t, t2 = read_lib(lib)
        s = si[r["sample_key"]]
        Ttot[s] += t2["count"].sum()
        x = t2[t2["ko"].isin(ki)].groupby("ko")["count"].sum()
        T2[s, [ki[k] for k in x.index]] += x.to_numpy()
        t = t[t["g"] != "unassigned"].copy()
        t["gi"] = t["g"].map(gi).fillna(gi["other"]).astype(int)
        g = t.groupby("gi")["count"].sum()
        G[s, g.index.to_numpy()] += g.to_numpy()
        t = t[t["ko"].isin(ki)]
        t["ki"] = t["ko"].map(ki)
        b = t.groupby(["ki", "gi"])["count"].sum()
        A[s] += np.bincount(b.index.get_level_values(0), weights=b.to_numpy(), minlength=len(kos))
        # library-level contributions to the cruise sums are added after T is known: store per sample
        if n % 200 == 0:
            print(f"  {n:,} / {len(info):,}", flush=True)
        r_s = (b.index.get_level_values(0).to_numpy(), b.index.get_level_values(1).to_numpy(), b.to_numpy())
        build.pending.setdefault(s, []).append(r_s)
    for s, parts in build.pending.items():
        c = ci[samp_cr[samples[s]]]
        for k_, g_, v in parts:
            np.add.at(S[c], (k_, g_), v / Ttot[s])
        D[c] += G[s] / Ttot[s]
    build.pending.clear()
    return dict(genera=genera, samples=samples, cruises=cruises, S=S, D=D, G=G, A=A, T2=T2, Ttot=Ttot,
                samp_cr=samp_cr.reindex(samples).to_numpy())  # fmt: skip


build.pending = {}


def clr_k(L):
    return L - L.mean(axis=1, keepdims=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, ya, cr, rows = d["kos"], d["ya"], d["cr"], d["rows"]
    tiles = d["unit"].index
    b = build(d, kos)
    genera, samples = b["genera"], b["samples"]
    say(f"samples {len(samples):,}; tiles {len(tiles):,}; KOs {len(kos):,}; genus carriers {len(genera)}")

    # coverage and the assigned / residual split, per KO
    cov = b["A"].sum(0) / b["T2"].sum(0)
    other_share = None
    Lall = clr_k(np.log(b["T2"] + 0.5))
    Lass = clr_k(np.log(b["A"] + 0.5))
    tile_of = rows.drop_duplicates("sample_id").set_index("sample_id")["tile_key"]

    def tile_mean(M):
        df = pd.DataFrame(M, index=samples)
        df = df[df.index.isin(tile_of.index)]
        return df.groupby(tile_of.reindex(df.index).to_numpy()).mean().reindex(tiles).to_numpy()

    Yall, Yass = tile_mean(Lall), tile_mean(Lass)
    res = Yall - Yass
    v_all = ((Yall - Yall.mean(0)) ** 2).sum(0)
    v_res = ((res - res.mean(0)) ** 2).sum(0)
    chk = np.abs(Yall - (d["y"])).max()
    say(f"check: rebuilt KO CLR (summed counts) vs main-model target, max |diff| {chk:.2e} (two-library samples differ, R78)")
    say(f"genus coverage per KO (assigned / all reads): median {np.median(cov):.3f} (10-90% {np.quantile(cov, .1):.3f}-"
        f"{np.quantile(cov, .9):.3f}); residual (unassigned) share of the KO CLR's tile variance: median "
        f"{np.median(v_res / v_all):.3f}")  # fmt: skip

    # technical design, as main_model.setup
    X = np.hstack([np.ones((len(tiles), 1)), d["plat"][:, None].astype(float),
                   SplineTransformer(n_knots=8, degree=3).fit_transform(d["logtot"][:, None])])  # fmt: skip

    def tech_adjust(M):
        beta, *_ = np.linalg.lstsq(X, M, rcond=None)
        fit = X @ beta
        return M - (fit - M.mean(0))

    # Granite-predicted genus composition (main-model pipeline)
    gpath = OUT / "genus_clr_samples.csv"
    Gc = np.log(b["G"] + 0.5)
    pd.DataFrame(Gc - Gc.mean(1, keepdims=True), index=samples, columns=genera).round(5).rename_axis("sample_key").to_csv(gpath)
    mm.TARGETS["genus_comp"] = gpath
    dg = mm.setup("genus_comp", fs, ks)
    assert (dg["unit"].index == tiles).all()
    pg, _ = mm.loco(dg, dg["ya"], [("granite", "cv")])
    pg = pg[("granite", "cv")]
    gr2 = 1 - ((dg["ya"] - pg) ** 2).sum(0) / ((dg["ya"] - dg["ya"].mean(0)) ** 2).sum(0)
    say(f"genus composition, Granite held-out R2 over {len(genera)} genus columns: median {np.median(gr2):.3f}")
    pi_hat = np.exp(pg - pg.max(1, keepdims=True))
    pi_hat /= pi_hat.sum(1, keepdims=True)
    pi_obs = b["G"] / b["G"].sum(1, keepdims=True)

    pred = {"oracle": np.full_like(ya, np.nan), "granite_route": np.full_like(ya, np.nan)}
    slopes = []
    St, Dt = b["S"].sum(0), b["D"].sum(0)
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        j = b["cruises"].index(c)
        F = (St - b["S"][j]) / np.maximum(Dt - b["D"][j], 1e-12)[None, :]  # k x g, training cruises only
        x_obs = tile_mean(clr_k(np.log(pi_obs @ F.T + 1e-12)))
        x_obs = tech_adjust(x_obs)
        x_hat = clr_k(np.log(pi_hat @ F.T + 1e-12))
        # calibration per KO on training tiles with the observed composition
        xm, ym = x_obs[tr].mean(0), ya[tr].mean(0)
        sl = ((x_obs[tr] - xm) * (ya[tr] - ym)).sum(0) / np.maximum(((x_obs[tr] - xm) ** 2).sum(0), 1e-12)
        slopes.append(sl)
        pred["oracle"][te] = ym + sl * (x_obs[te] - xm)
        # Granite route: the held-out tile's predicted composition, centred like the training x (tech part is
        # already out of the predicted genus CLR)
        xh_tr_mean = x_hat[tr].mean(0)
        pred["granite_route"][te] = ym + sl * (x_hat[te] - xh_tr_mean)
    z = np.load(mm.OUT / "predictions_clr_all_granite_cv.npz", allow_pickle=True)
    assert (z["tile"] == tiles.to_numpy()).all() and list(z["ko"]) == list(kos)
    pred["granite_direct"] = z["predicted"].astype(float)
    ss = ((ya - ya.mean(0)) ** 2).sum(0)
    out = pd.DataFrame(index=pd.Index(kos, name="ko"))
    for m, p in pred.items():
        out[f"r2_{m}"] = 1 - ((ya - p) ** 2).sum(0) / ss
    out["calib_slope_median"] = np.median(np.vstack(slopes), 0)
    out["genus_coverage"] = cov
    out["residual_share"] = v_res / v_all
    ce = pd.read_csv(mm.OUT / "ko_ceiling.csv", index_col="ko")["ceiling"].reindex(kos)
    out["ceiling"] = ce.to_numpy()
    for m in pred:
        out[f"frac_{m}"] = out[f"r2_{m}"] / out["ceiling"].clip(lower=0.1)
    out = out.join(pd.read_csv(REPO / "data" / "targets" / "domain_split" / "ko_classes.csv", index_col=0))
    car = pd.read_csv(kc.OUT / "level6" / "ko_carrier.csv", index_col="ko")[["carrier", "dominance"]].add_suffix("_genus")
    out = out.join(car)
    out.round(4).to_csv(OUT / "ko_composition.csv")
    summary(out)


def summary(o):
    say("")
    for m in ("oracle", "granite_route", "granite_direct"):
        say(f"{m:15s} R2 median {o[f'r2_{m}'].median():.3f} (IQR {o[f'r2_{m}'].quantile(.25):.3f}-{o[f'r2_{m}'].quantile(.75):.3f}); "
            f"R2/ceiling median {o[f'frac_{m}'].median():.3f}")  # fmt: skip
    gd, gr, orc = o["r2_granite_direct"], o["r2_granite_route"], o["r2_oracle"]
    say(f"direct - route: median {(gd - gr).median():+.3f}; >= +0.1 for {(gd - gr >= 0.1).sum():,}; <= -0.1 for {(gd - gr <= -0.1).sum():,}")
    say(f"direct - oracle: median {(gd - orc).median():+.3f}; >= +0.1 for {(gd - orc >= 0.1).sum():,}; oracle >= direct + 0.1 for {(orc - gd >= 0.1).sum():,}")
    say(f"r(oracle, direct) {np.corrcoef(orc, gd)[0, 1]:.3f}; r(route, direct) {np.corrcoef(gr, gd)[0, 1]:.3f}")
    rides = (orc >= 0.5 * o["ceiling"]) & (gd - gr < 0.1)
    content = (gd - gr >= 0.1) & (gd - orc >= 0.1)
    say(f"rides along (oracle >= half the ceiling and direct within 0.1 of route): {rides.sum():,}; gene-content signal "
        f"(direct ahead of both route and oracle by >= 0.1): {content.sum():,}")  # fmt: skip
    o = o.assign(dom=np.select([o["euk_gene_share"] > 0.9, o["euk_gene_share"] <= 0.1], ["eukaryotic", "prokaryotic"], "mixed"))
    say("\nby domain (KO gene share; median R2 oracle / route / direct; coverage; residual share; n rides / content):")
    for k, g in o.groupby("dom"):
        say(f"  {k:12s} n {len(g):5,}: {g['r2_oracle'].median():.3f} / {g['r2_granite_route'].median():.3f} / "
            f"{g['r2_granite_direct'].median():.3f}; coverage {g['genus_coverage'].median():.3f}; residual "
            f"{g['residual_share'].median():.3f}; {rides[g.index].sum()} / {content[g.index].sum()}")  # fmt: skip
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__" and "--figure" not in sys.argv:
    main()


def figure():
    """figures/output/ko_composition.png/pdf. a: oracle vs Granite direct; b: Granite route vs Granite direct; c: R2 /
    ceiling per route by KO domain (reference-gene share)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    o = pd.read_csv(OUT / "ko_composition.csv", index_col="ko")
    gl = pd.read_csv(mm.OUT / "ko_categories.csv", index_col="ko")["gene"]
    dom = np.select([o["euk_gene_share"] > 0.9, o["euk_gene_share"] <= 0.1], ["Eukaryotic", "Prokaryotic"], "Mixed")
    COL = {"Prokaryotic": "#33a02c", "Mixed": "#7f7f7f", "Eukaryotic": "#6a3d9a"}
    cols = pd.Series(dom, index=o.index).map(COL)
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={"width_ratios": [1, 1, 1.1]})
    lo, hi = -0.4, 1.0
    content = (o["r2_granite_direct"] - o["r2_granite_route"] >= 0.1) & (o["r2_granite_direct"] - o["r2_oracle"] >= 0.1)
    for a, xcol, xl in [(ax[0], "r2_oracle", "Taxonomy, observed genera (oracle), R²"),
                        (ax[1], "r2_granite_route", "Taxonomy, Granite-predicted genera, R²")]:  # fmt: skip
        a.plot([lo, hi], [lo, hi], color="#555555", lw=0.8)
        a.scatter(o[xcol], o["r2_granite_direct"], s=3, c=cols, alpha=0.35, lw=0, rasterized=True)
        a.scatter(o.loc[content, xcol], o.loc[content, "r2_granite_direct"], s=14, facecolor="none", edgecolor="black", lw=0.7)
        a.set_xlim(lo, hi)
        a.set_ylim(lo, 0.8)
        a.set_xlabel(xl)
        a.set_ylabel("Granite direct, R²")
    for k, off in {"mtsT": (-14, 8), "glsA": (-16, 6), "ureAB": (-22, -4), "petM": (-22, 10)}.items():
        i = gl[gl == k].index.intersection(o.index)
        if len(i):
            r = o.loc[i[0]]
            ax[0].annotate(k, (r["r2_oracle"], r["r2_granite_direct"]), xytext=off, textcoords="offset points",
                           fontsize=6.5, fontweight="bold", ha="right", arrowprops={"arrowstyle": "-", "lw": 0.5})  # fmt: skip
    c = ax[2]
    routes = [("frac_oracle", "Oracle"), ("frac_granite_route", "Granite route"), ("frac_granite_direct", "Granite direct")]
    doms = ["Prokaryotic", "Mixed", "Eukaryotic"]
    w = 0.25
    for j, (col, lab) in enumerate(routes):
        data = [o.loc[dom == dd, col].clip(-1, 1.5).to_numpy() for dd in doms]
        pos = np.arange(3) + (j - 1) * w
        bp = c.boxplot(data, positions=pos, widths=w * 0.85, showfliers=False, patch_artist=True,
                       medianprops={"color": "black", "lw": 1}, whiskerprops={"lw": 0.6}, capprops={"lw": 0.6})  # fmt: skip
        for p_, dd in zip(bp["boxes"], doms):
            p_.set_facecolor(COL[dd])
            p_.set_alpha([0.25, 0.55, 0.9][j])
            p_.set_linewidth(0.5)
    c.axhline(0, color="#999999", lw=0.6)
    c.axhline(1, color="#999999", lw=0.6, ls="--")
    c.set_xticks(range(3), [f"{dd}\n({(dom == dd).sum():,})" for dd in doms])
    c.set_ylabel("Held-out R² / within-tile ceiling")
    from matplotlib.patches import Patch

    c.legend([Patch(facecolor="#555555", alpha=a_) for a_ in (0.25, 0.55, 0.9)], [r[1] for r in routes], frameon=False,
             fontsize=6.5, loc="upper left", bbox_to_anchor=(0, 1.08), ncol=3, handlelength=1, columnspacing=0.8)  # fmt: skip
    for i, a in enumerate(ax):
        a.text(-0.2, 1.02, "abc"[i], transform=a.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.tight_layout(w_pad=1.0)
    for ext in ("png", "pdf"):
        fig.savefig(REPO / "figures" / "output" / f"ko_composition.{ext}", dpi=300)


if __name__ == "__main__" and "--figure" in sys.argv:
    figure()
