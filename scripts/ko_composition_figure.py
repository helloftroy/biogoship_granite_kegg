#!/usr/bin/env python3
"""R84: combined figure, taxonomy oracle -> community route -> Granite direct, for presence (patchy KOs) and abundance
(core and patchy KOs), by read-based domain.

Markers in a fixed order per group: oracle (observed genus composition x gene content per genus, R80/R81), route
(5 Granite-predicted community axes mapped linearly to the gene, R82), direct (Granite on the gene: main model for
core abundance; hurdle Granite-only presence and Granite abundance-where-present for patchy KOs). Median with IQR.
  presence   within-cruise AUC (no within-tile ceiling exists for presence; chance = 0.5)
  abundance  held-out R2 / within-tile ceiling (ceiling floored at 0.1)

prep: the 5-axis route for the patchy KOs (not computed before). Per fold (one cruise held out, main-model folds):
PCA of the training tiles' genus CLR, 5 axes; Granite -> axes (ridge, cv); hurdle tiles mapped 1:1 to main-model
tiles (R81).
  presence   OLS of the 0/1 tile presence on the observed axes (training tiles), scored with the predicted axes of the
             held-out tiles; within-cruise AUC (ranking only)
  abundance  on present tiles, technical part removed in-sample (platform + read-pair spline); OLS on observed axes
             (training), applied to predicted axes (held out); pooled R2
Outputs: data/results/ko_composition/hurdle_axes_route.csv; figures/output/ko_composition_all.png/pdf
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/ko_composition_figure.py --parts prep figure
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
OUT = REPO / "data" / "results" / "ko_composition"
HD = REPO / "data" / "results" / "hurdle"
BX = REPO / "data" / "results" / "benchmark_export"
FIG = REPO / "figures" / "output"
M = 5
UREASE = "K14048"


def within_auc(y, p, cr):
    w = [(roc_auc_score(y[cr == c], p[cr == c]), (cr == c).sum()) for c in np.unique(cr) if 0 < y[cr == c].mean() < 1]
    return np.average([a for a, _ in w], weights=[n for _, n in w]) if w else np.nan


def prep():
    import main_model as mm
    from water_mass_test import features

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    mm.TARGETS["genus_comp"] = OUT / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    Gy, cr_main = dg["ya"], d["cr"]
    tp = pd.read_csv(HD / "presence_tile.csv.gz", index_col=0)
    ta = pd.read_csv(HD / "abundance_tile.csv.gz", index_col=0).reindex(tp.index)[tp.columns]
    tiles = pd.read_csv(BX / "tiles.csv", index_col="tile_key").loc[tp.index]
    tile_of = d["rows"].drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    pos = pd.Series(np.arange(len(d["unit"])), index=d["unit"].index)
    mem = tiles["sample_keys"].str.split(";").explode()
    mt = mem.map(tile_of).dropna().groupby(level=0)
    assert (mt.nunique() == 1).all()
    hpos = pos[mt.first().reindex(tp.index)].to_numpy()
    cr = tiles["cruise"].to_numpy()
    assert (cr == cr_main[hpos]).all()
    plat = (tiles["platform_group"] == "NovaSeq 6000 group").to_numpy()
    logd = pd.read_csv(HD / "tile_depth.csv", index_col=0)["log10_read_pairs"].reindex(tp.index).to_numpy()
    X = np.hstack([np.ones((len(tp), 1)), plat[:, None].astype(float), SplineTransformer(n_knots=8, degree=3).fit_transform(logd[:, None])])
    # per fold: observed axes for every main tile (PCA of the training tiles) and predicted axes for the held-out tiles
    Zobs, Zhat = {}, np.full((len(Gy), M), np.nan)
    for c in np.unique(cr_main):
        te, tr = cr_main == c, cr_main != c
        mu = Gy[tr].mean(0)
        _, _, Vt = np.linalg.svd(Gy[tr] - mu, full_matrices=False)
        Zobs[c] = (Gy - mu) @ Vt[:M].T
        xtr, xte = mm.features_for("granite", d, np.where(tr)[0], np.where(te)[0], {})
        Zhat[te], _ = mm.ridge(xtr, Zobs[c][tr], xte, "cv", cr_main[tr])
    yP, yA = tp.to_numpy().astype(float), ta.to_numpy()
    # presence: one OLS per fold for all KOs at once
    sP = np.full_like(yP, np.nan)
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        A = np.hstack([np.ones((tr.sum(), 1)), Zobs[c][hpos[tr]]])
        beta, *_ = np.linalg.lstsq(A, yP[tr], rcond=None)
        sP[te] = np.hstack([np.ones((te.sum(), 1)), Zhat[hpos[te]]]) @ beta
    auc = [within_auc(yP[:, j], sP[:, j], cr) for j in range(yP.shape[1])]
    r2 = []
    for j in range(yP.shape[1]):
        m = (yP[:, j] == 1) & ~np.isnan(yA[:, j])
        if m.sum() < 30:
            r2.append(np.nan)
            continue
        Xm = X[m]
        beta, *_ = np.linalg.lstsq(Xm, yA[m, j], rcond=None)
        y = yA[m, j] - (Xm @ beta - yA[m, j].mean())
        crm, hp = cr[m], hpos[m]
        p = np.full(m.sum(), np.nan)
        for c in np.unique(crm):
            te, tr = crm == c, crm != c
            A = np.hstack([np.ones((tr.sum(), 1)), Zobs[c][hp[tr]]])
            b, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
            p[te] = np.hstack([np.ones((te.sum(), 1)), Zhat[hp[te]]]) @ b
        r2.append(1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    out = pd.DataFrame({"auc_within_axes_route": auc, "abund_r2_axes_route": r2}, index=pd.Index(tp.columns, name="ko"))
    out.round(4).to_csv(OUT / "hurdle_axes_route.csv")
    a = pd.read_csv(OUT / "ko_composition_all.csv", index_col="ko").query("set == 'patchy'").join(out)
    print("patchy, median by domain: presence AUC oracle / axes route / Granite; abundance R2 oracle / axes route / Granite")
    for k, g in [("all", a), *a.groupby("domain")]:
        print(f"  {k:12s} n {len(g):5,}: {g['auc_within_oracle'].median():.3f} / {g['auc_within_axes_route'].median():.3f} / "
              f"{g['auc_within_granite'].median():.3f}; {g['abund_r2_oracle'].median():.3f} / {g['abund_r2_axes_route'].median():.3f} / "
              f"{g['abund_r2_direct'].median():.3f}")  # fmt: skip


def table():
    a = pd.read_csv(OUT / "ko_composition_all.csv", index_col="ko")
    core_axes = pd.read_csv(OUT / "community_axes_ko.csv", index_col="ko")["r2_linear_route_m5"]
    h = pd.read_csv(OUT / "hurdle_axes_route.csv", index_col="ko")
    a["abund_r2_axes_route"] = np.where(a["set"] == "core", core_axes.reindex(a.index), h["abund_r2_axes_route"].reindex(a.index))
    a["auc_within_axes_route"] = h["auc_within_axes_route"].reindex(a.index)
    ce = a["abund_ceiling"].clip(lower=0.1)
    for s in ("oracle", "axes_route", "direct"):
        a[f"frac_{s}"] = a[f"abund_r2_{s}"] / ce
    return a


def figure():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    a = table()
    doms = ["eukaryotic", "mixed", "prokaryotic"]
    COL = {"eukaryotic": "#6a3d9a", "mixed": "#7f7f7f", "prokaryotic": "#33a02c"}
    MK = [("oracle", "Taxonomy known (oracle)", "o", "white"), ("route", "Community route from Granite", "s", "light"),
          ("direct", "Granite direct", "D", "full")]  # fmt: skip
    off = np.array([-0.22, 0, 0.22])
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 5.0), gridspec_kw={"height_ratios": [1, 1.25]})

    def draw(axx, x0, vals, color):
        for i, ((_, _, mk, fill), v) in enumerate(zip(MK, vals)):
            v = v[np.isfinite(v)]
            q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
            x = x0 + off[i]
            axx.plot([x, x], [q1, q3], color=color, lw=1.6, solid_capstyle="butt", zorder=2)
            fc = {"white": "white", "light": color, "full": color}[fill]
            axx.plot(x, med, mk, ms=6.5, mfc=fc, mec=color, mew=1.2, alpha=1 if fill != "light" else 0.55, zorder=3)
            if fill == "light":
                axx.plot(x, med, mk, ms=6.5, mfc="none", mec=color, mew=1.2, zorder=4)

    # presence
    p = ax[0]
    p.axhline(0.5, color="#999999", lw=0.7, ls="--")
    for i, dd in enumerate(doms):
        g = a[(a["set"] == "patchy") & (a["domain"] == dd)]
        draw(p, i, [g["auc_within_oracle"].to_numpy(), g["auc_within_axes_route"].to_numpy(), g["auc_within_granite"].to_numpy()], COL[dd])
    p.set_xticks(range(3), [f"{dd.capitalize()}\n(patchy, {((a['set'] == 'patchy') & (a['domain'] == dd)).sum():,})" for dd in doms])
    p.set_xlim(-0.6, 2.6)
    p.set_ylim(0.4, 0.95)
    p.set_ylabel("Presence, within-cruise AUC")
    # abundance
    b = ax[1]
    b.axhline(0, color="#999999", lw=0.7)
    b.axhline(1, color="#999999", lw=0.7, ls="--")
    xt, xl = [], []
    for i, dd in enumerate(doms):
        for j, st in enumerate(["core", "patchy"]):
            x0 = i * 2.4 + j * 1.0
            g = a[(a["set"] == st) & (a["domain"] == dd)]
            draw(b, x0, [g["frac_oracle"].to_numpy(), g["frac_axes_route"].to_numpy(), g["frac_direct"].to_numpy()], COL[dd])
            xt.append(x0)
            xl.append(f"{st}\n{len(g):,}")
        b.text(i * 2.4 + 0.5, -0.2, dd.capitalize(), transform=b.get_xaxis_transform(), ha="center", va="top", fontsize=8,
               fontweight="bold", color=COL[dd])
    u = a.loc[UREASE]
    xu = 2 * 2.4 + 0.5  # between the prokaryotic core and patchy groups
    for i, s in enumerate(["oracle", "axes_route", "direct"]):
        fc = {"white": "white", "light": "#999999", "full": "black"}[MK[i][3]]
        b.plot(xu + off[i] * 0.55, u[f"frac_{s}"], marker=MK[i][2], ms=4.5, mfc=fc, mec="black", mew=0.9, zorder=5)
    b.text(xu, min(u["frac_oracle"], u["frac_axes_route"], u["frac_direct"]) - 0.08, "urease\n(ureAB, core)", ha="center",
           va="top", fontsize=7, fontweight="bold")
    b.set_xticks(xt, xl, fontsize=7)
    b.set_xlim(-0.6, 2 * 2.4 + 1.6)
    b.set_ylim(-0.45, 1.25)
    b.set_ylabel("Abundance: held-out R² / ceiling")
    handles = [plt.Line2D([], [], marker=mk, ls="", ms=6.5, mfc={"white": "white", "light": "#bbbbbb", "full": "#555555"}[f],
                          mec="#555555", mew=1.2, label=lab) for _, lab, mk, f in MK]  # fmt: skip
    p.legend(handles=handles, frameon=False, fontsize=7, loc="upper right", ncol=3, bbox_to_anchor=(1.0, 1.12), handletextpad=0.3)
    for i, axx in enumerate(ax):
        axx.text(-0.1, 1.02, "ab"[i], transform=axx.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.tight_layout(h_pad=2.2)
    fig.subplots_adjust(bottom=0.14, left=0.11)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"ko_composition_all.{ext}", dpi=300)
    # numbers behind the figure
    rows = []
    for st in ["patchy", "core"]:
        for dd in doms:
            g = a[(a["set"] == st) & (a["domain"] == dd)]
            r = {"set": st, "domain": dd, "n": len(g)}
            for s in ("oracle", "axes_route", "direct"):
                v = g[f"frac_{s}"]
                r[f"abund_frac_{s}"] = f"{v.median():.3f} ({v.quantile(.25):.3f}-{v.quantile(.75):.3f})"
            if st == "patchy":
                for s, col in (("oracle", "auc_within_oracle"), ("axes_route", "auc_within_axes_route"), ("direct", "auc_within_granite")):
                    v = g[col]
                    r[f"auc_{s}"] = f"{v.median():.3f} ({v.quantile(.25):.3f}-{v.quantile(.75):.3f})"
            rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "figure_numbers.csv", index=False)
    print(t.to_string(index=False))
    print("urease:", {s: round(float(u[f"frac_{s}"]), 3) for s in ("oracle", "axes_route", "direct")},
          {s: round(float(u[f"abund_r2_{s}"]), 3) for s in ("oracle", "axes_route", "direct")}, "ceiling", round(float(u["abund_ceiling"]), 3))  # fmt: skip


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", nargs="+", default=["prep", "figure"], choices=["prep", "figure"])
    for part in ap.parse_args().parts:
        {"prep": prep, "figure": figure}[part]()
