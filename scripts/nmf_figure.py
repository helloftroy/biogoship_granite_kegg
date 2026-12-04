#!/usr/bin/env python3
"""R86: community-state figure with the five Hellinger NMF states (R85) as the route.

Panels
  a  abundance, core and patchy KOs by read-based domain: oracle (genus composition x gene content, R80/R81) ->
     NMF-5 route (Granite -> 5 state fractions -> linear map to the KO) -> Granite direct; median R2 / within-tile
     ceiling with IQR; urease marked. (Presence row with the same route: supplementary figure.)
  b  route skill vs k (NMF Hellinger and PCA), median R2 / ceiling over the 3,933 core KOs; Granite direct as a line
  c  the five states: key genera (excess share in the state over the mean of the other states), Granite R2 of the
     state fraction, strongest Spearman correlation with an environmental variable
  d  A16N-2023 (held out): observed vs Granite-predicted fraction of the cold/productive and tropical states along
     latitude

prep: NMF-5 route for the patchy KOs (presence AUC within cruise, abundance R2 where present), as R84's prep but with
the Hellinger NMF-5 fractions (per fold: NMF on the training tiles, every tile projected; Granite -> fractions, ridge
cv) instead of 5 PCA axes. Also writes tile_meta.csv (latitude etc. per main-model tile) for panel d.

Outputs: data/results/ko_composition/nmf/{hurdle_nmf_route.csv, tile_meta.csv, figure_numbers.csv};
figures/output/community_states.png/pdf, community_states_presence.png/pdf (supplement)
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/nmf_figure.py --parts prep figure
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
from ko_composition_figure import within_auc  # noqa: E402
from state_names import WRAP_K5  # noqa: E402

SRC = REPO / "data" / "results" / "ko_composition"
OUT = SRC / "nmf"
HD = REPO / "data" / "results" / "hurdle"
BX = REPO / "data" / "results" / "benchmark_export"
FIG = REPO / "figures" / "output"
K = 5
TRANSECT = "A13.5-2024"  # best-tracked long meridional section (R86 addendum); A16N-2023 was the first draft
UREASE = "K14048"
# states ordered warm -> cold (R85 all-tile labels c1..c5)
# names: scripts/state_names.py (R95 addendum); R85 labels c1..c5 = *_all keys there
STATES = [(c, WRAP_K5[f"{c}_all"], col) for c, col in
          (("c4", "#D55E00"), ("c1", "#E69F00"), ("c3", "#CC79A7"), ("c2", "#56B4E9"), ("c5", "#0072B2"))]  # fmt: skip
COVLAB = {"temperature": "temperature", "abs_lat": "|latitude|", "nitrate": "nitrate", "phosphate": "phosphate",
          "euk_share": "eukaryote share"}  # fmt: skip


def prep():
    import main_model as mm
    from ko_community_nmf import nmf_fit, norm
    from water_mass_test import features

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    mm.TARGETS["genus_comp"] = SRC / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    cr_main = d["cr"]
    P = np.exp(dg["ya"] - dg["ya"].max(1, keepdims=True))
    P = np.sqrt(P / P.sum(1, keepdims=True))
    u = d["unit"]
    pd.DataFrame({"cruise": cr_main, "lat": u["sample_lat"].to_numpy(), "lon": u["sample_lon"].to_numpy(),
                  "temperature": u["temperature_c"].to_numpy()}, index=u.index).to_csv(OUT / "tile_meta.csv")  # fmt: skip
    tp = pd.read_csv(HD / "presence_tile.csv.gz", index_col=0)
    ta = pd.read_csv(HD / "abundance_tile.csv.gz", index_col=0).reindex(tp.index)[tp.columns]
    tiles = pd.read_csv(BX / "tiles.csv", index_col="tile_key").loc[tp.index]
    tile_of = d["rows"].drop_duplicates("sample_id").set_index("sample_id")["tile_key"]
    pos = pd.Series(np.arange(len(u)), index=u.index)
    mt = tiles["sample_keys"].str.split(";").explode().map(tile_of).dropna().groupby(level=0)
    assert (mt.nunique() == 1).all()
    hpos = pos[mt.first().reindex(tp.index)].to_numpy()
    cr = tiles["cruise"].to_numpy()
    assert (cr == cr_main[hpos]).all()
    plat = (tiles["platform_group"] == "NovaSeq 6000 group").to_numpy()
    logd = pd.read_csv(HD / "tile_depth.csv", index_col=0)["log10_read_pairs"].reindex(tp.index).to_numpy()
    X = np.hstack([np.ones((len(tp), 1)), plat[:, None].astype(float), SplineTransformer(n_knots=8, degree=3).fit_transform(logd[:, None])])
    Wobs, What = {}, np.full((len(P), K), np.nan)
    for c in np.unique(cr_main):
        te, tr = cr_main == c, cr_main != c
        m, W = nmf_fit(P[tr], K, "hel")
        Wobs[c], _ = norm(m.transform(P), m.components_)
        xtr, xte = mm.features_for("granite", d, np.where(tr)[0], np.where(te)[0], {})
        What[te], _ = mm.ridge(xtr, Wobs[c][tr], xte, "cv", cr_main[tr])
        print(f"  fold {c}", flush=True)
    yP, yA = tp.to_numpy().astype(float), ta.to_numpy()
    sP = np.full_like(yP, np.nan)
    for c in np.unique(cr):
        te, tr = cr == c, cr != c
        A = np.hstack([np.ones((tr.sum(), 1)), Wobs[c][hpos[tr]]])
        beta, *_ = np.linalg.lstsq(A, yP[tr], rcond=None)
        sP[te] = np.hstack([np.ones((te.sum(), 1)), What[hpos[te]]]) @ beta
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
            A = np.hstack([np.ones((tr.sum(), 1)), Wobs[c][hp[tr]]])
            b, *_ = np.linalg.lstsq(A, y[tr], rcond=None)
            p[te] = np.hstack([np.ones((te.sum(), 1)), What[hp[te]]]) @ b
        r2.append(1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    out = pd.DataFrame({"auc_within_nmf_route": auc, "abund_r2_nmf_route": r2}, index=pd.Index(tp.columns, name="ko"))
    out.round(4).to_csv(OUT / "hurdle_nmf_route.csv")
    print(f"patchy NMF-5 route: median AUC {np.nanmedian(auc):.3f}, median abundance R2 {np.nanmedian(r2):.3f}")


def table():
    a = pd.read_csv(SRC / "ko_composition_all.csv", index_col="ko")
    core = pd.read_csv(OUT / "nmf_route_ko.csv", index_col="ko")[f"r2_route_hel_k{K}"]
    h = pd.read_csv(OUT / "hurdle_nmf_route.csv", index_col="ko")
    a["abund_r2_route"] = np.where(a["set"] == "core", core.reindex(a.index), h["abund_r2_nmf_route"].reindex(a.index))
    a["auc_within_route"] = h["auc_within_nmf_route"].reindex(a.index)
    ce = a["abund_ceiling"].clip(lower=0.1)
    for s in ("oracle", "route", "direct"):
        a[f"frac_{s}"] = a[f"abund_r2_{s}"] / ce
    return a


def key_genera(n=5):
    H = pd.read_csv(OUT / f"nmf_components_hel_k{K}.csv", index_col="genus")
    out = {}
    for c in H.columns:
        ex = (H[c] - H.drop(columns=c).mean(1)).drop("other", errors="ignore")
        out[c] = ex.sort_values(ascending=False).head(n)
    return out


MK = [("oracle", "Oracle (taxonomy known)", "o", "white"), ("route", "Route (NMF-5 states)", "s", "light"),
      ("direct", "Granite direct", "D", "full")]  # fmt: skip
DOMS = ["eukaryotic", "mixed", "prokaryotic"]
DCOL = {"eukaryotic": "#6a3d9a", "mixed": "#7f7f7f", "prokaryotic": "#33a02c"}
OFF = np.array([-0.22, 0, 0.22])


def draw(axx, x0, vals, color, plt):
    for i, ((_, _, mk, fill), v) in enumerate(zip(MK, vals)):
        v = v[np.isfinite(v)]
        q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
        x = x0 + OFF[i]
        axx.plot([x, x], [q1, q3], color=color, lw=1.6, solid_capstyle="butt", zorder=2)
        fc = {"white": "white", "light": color, "full": color}[fill]
        axx.plot(x, med, mk, ms=6, mfc=fc, mec=color, mew=1.2, alpha=0.55 if fill == "light" else 1, zorder=3)
        if fill == "light":
            axx.plot(x, med, mk, ms=6, mfc="none", mec=color, mew=1.2, zorder=4)


def legend_handles(plt):
    return [plt.Line2D([], [], marker=mk, ls="", ms=6, mfc={"white": "white", "light": "#bbbbbb", "full": "#555555"}[f],
                       mec="#555555", mew=1.2, label=lab) for _, lab, mk, f in MK]  # fmt: skip


def panel_a(b, a, plt):
    b.axhline(0, color="#999999", lw=0.7)
    b.axhline(1, color="#999999", lw=0.7, ls="--")
    xt, xl = [], []
    for i, dd in enumerate(DOMS):
        for j, st in enumerate(["core", "patchy"]):
            x0 = i * 2.4 + j * 1.0
            g = a[(a["set"] == st) & (a["domain"] == dd)]
            draw(b, x0, [g["frac_oracle"].to_numpy(), g["frac_route"].to_numpy(), g["frac_direct"].to_numpy()], DCOL[dd], plt)
            xt.append(x0)
            xl.append(f"{st}\n{len(g):,}")
        b.text(i * 2.4 + 0.5, -0.19, dd.capitalize(), transform=b.get_xaxis_transform(), ha="center", va="top",
               fontsize=8, fontweight="bold", color=DCOL[dd])  # fmt: skip
    u = a.loc[UREASE]
    xu = 2 * 2.4 + 0.5
    for i, s in enumerate(["oracle", "route", "direct"]):
        fc = {"white": "white", "light": "#999999", "full": "black"}[MK[i][3]]
        b.plot(xu + OFF[i] * 0.55, u[f"frac_{s}"], marker=MK[i][2], ms=4.5, mfc=fc, mec="black", mew=0.9, zorder=5)
    b.text(xu + 0.05, max(u[f"frac_{s}"] for s in ("oracle", "route", "direct")) + 0.05, "urease", ha="center", va="bottom",
           fontsize=7, fontweight="bold")  # fmt: skip
    b.set_xticks(xt, xl, fontsize=7)
    b.set_xlim(-0.6, 2 * 2.4 + 1.6)
    b.set_ylim(-0.3, 1.05)
    b.set_ylabel("Abundance: held-out R² / ceiling")
    b.legend(handles=legend_handles(plt), frameon=False, fontsize=6.5, loc="lower left", ncol=3, bbox_to_anchor=(-0.02, 1.0),
             handletextpad=0.2, columnspacing=0.8)  # fmt: skip


def panel_b(ax, plt):
    t = pd.read_csv(OUT / "nmf_route.csv")
    direct = pd.read_csv(OUT / "nmf_route_ko.csv", index_col="ko").eval("r2_direct / ceiling").median()
    for v, lab, col, mk in [("hel", "NMF states", "#222222", "o"), ("pca", "PCA axes", "#999999", "s")]:
        s = t[t["variant"] == v].sort_values("k")
        ax.plot(s["k"], s["route_frac"], marker=mk, ms=4, color=col, lw=1.3, mfc=col if v == "hel" else "white", mew=1.1)
        if v == "pca":
            ax.text(20.6, s["route_frac"].iloc[-1], lab, fontsize=7, color=col, va="center", ha="left")
        else:
            ax.text(3.4, 0.028, lab, fontsize=7, color=col, va="center", ha="left")
    ax.axhline(direct, color="#555555", lw=0.9, ls="--")
    ax.text(20.4, direct - 0.004, "Granite direct", fontsize=7, color="#555555", va="top", ha="right")
    s5 = t[(t["variant"] == "hel") & (t["k"] == K)].iloc[0]
    ax.annotate("k = 5", (K, s5["route_frac"]), xytext=(7, 0.11), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6, color="#222222"))
    ax.set_xlabel("Number of community states / axes (k)")
    ax.set_ylabel("Route skill: median R² / ceiling")
    ax.set_xticks([2, 5, 10, 15, 20])
    ax.set_xlim(1.5, 20.5)
    ax.set_ylim(0, 0.22)


def panel_c(ax, plt):
    st = pd.read_csv(OUT / f"nmf_states_hel_k{K}.csv").set_index("component")
    kg = key_genera()
    ax.axis("off")
    n = len(STATES)
    rowh = 1.0 / n
    for i, (c, name, col) in enumerate(STATES):
        y0 = 1 - (i + 1) * rowh
        r = st.loc[c]
        rhos = {k: r[f"rho_{k}"] for k in COVLAB}
        best = max(rhos, key=lambda k: abs(rhos[k]))
        ax.add_patch(plt.Rectangle((0.0, y0 + 0.12 * rowh), 0.015, 0.76 * rowh, color=col, transform=ax.transAxes, clip_on=False))
        ax.text(0.03, y0 + 0.88 * rowh, name, transform=ax.transAxes, fontsize=6.8, fontweight="bold", va="top", linespacing=0.95)
        ax.text(0.03, y0 + (0.38 if "\n" in name else 0.53) * rowh, f"Granite R² {r['granite_r2']:.2f}", transform=ax.transAxes, fontsize=6.5, va="center")
        ax.text(0.03, y0 + (0.17 if "\n" in name else 0.30) * rowh, f"ρ {rhos[best]:+.2f} with {COVLAB[best]}", transform=ax.transAxes, fontsize=6.3, va="center",
                color="#444444")  # fmt: skip
        g = kg[c]
        xmax = g.max()  # bars scaled within each state; values printed
        bh = 0.76 * rowh / len(g)
        for j, (gen, v) in enumerate(g.items()):
            yy = y0 + 0.88 * rowh - (j + 0.5) * bh
            w = 0.22 * v / xmax
            ax.add_patch(plt.Rectangle((0.69, yy - bh * 0.36), w, bh * 0.72, color=col, transform=ax.transAxes, lw=0))
            ax.text(0.68, yy, gen.split(";")[-1], transform=ax.transAxes, fontsize=6.3, va="center", ha="right", style="italic")
            ax.text(0.69 + w + 0.01, yy, f"{100 * v:.1f}", transform=ax.transAxes, fontsize=5.8, va="center", color="#555555")
    ax.text(0.69, 1.01, "Key genera, excess share (%)", transform=ax.transAxes, fontsize=6.5, color="#444444", va="bottom")


def panel_d(ax, plt):
    meta = pd.read_csv(OUT / "tile_meta.csv", index_col="tile_key")
    w = pd.read_csv(OUT / f"nmf_weights_hel_k{K}.csv", index_col="tile_key").join(meta[["lat"]])
    s = w[w["cruise"] == TRANSECT].sort_values("lat")
    bins = np.floor(s["lat"] / 2) * 2 + 1
    for c, name, col in [STATES[0], STATES[-1]]:
        ax.plot(s["lat"], s[f"{c}_obs_fold"], color=col, lw=0, marker="o", ms=2, alpha=0.35)
        g = s.groupby(bins)[[f"{c}_obs_fold", f"{c}_granite"]].mean()
        ax.plot(g.index, g[f"{c}_obs_fold"], color=col, lw=1.5)
        ax.plot(g.index, g[f"{c}_granite"], color=col, lw=1.5, ls=(0, (3, 1.5)))
        left = g[f"{c}_obs_fold"].idxmax() < s["lat"].median()  
        # cold label in the empty band right of its descent, warm label top right above its curve
        ax.text(-38 if left else s["lat"].max() + 1, 0.50 if left else 0.80, name, color=col, fontsize=6.8, fontweight="bold",
                ha="left" if left else "right", va="bottom", linespacing=0.95)  # fmt: skip
        r = np.corrcoef(s[f"{c}_obs_fold"], s[f"{c}_granite"])[0, 1]
        print(f"  {TRANSECT} {name}: r obs vs Granite {r:.3f}")
    ax.axhline(0, color="#bbbbbb", lw=0.5)
    ax.set_xlabel(f"Latitude (°N), {TRANSECT} (held out; 2° bins)")
    ax.set_ylabel("State fraction of the community")
    ax.legend(handles=[plt.Line2D([], [], color="#444444", lw=1.5, label="observed"),
                       plt.Line2D([], [], color="#444444", lw=1.5, ls=(0, (3, 1.5)), label="Granite-predicted")],
              frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=2, handlelength=2.2)
    ax.set_ylim(-0.08, 1.05)


def figure():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    a = table()
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1], height_ratios=[1, 1.05], hspace=0.42, wspace=0.32,
                          left=0.08, right=0.92, top=0.97, bottom=0.08)  # fmt: skip
    axa, axb, axc, axd = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    panel_a(axa, a, plt)
    panel_b(axb, plt)
    panel_c(axc, plt)
    panel_d(axd, plt)
    for lab, axx, dx in [("a", axa, -0.13), ("b", axb, -0.2), ("c", axc, -0.02), ("d", axd, -0.2)]:
        axx.text(dx, 1.03, lab, transform=axx.transAxes, fontsize=10, fontweight="bold", va="bottom")
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig2_community_states.{ext}", dpi=300)
    plt.close(fig)

    # supplement: presence with the NMF route
    fig, p = plt.subplots(figsize=(4.2, 2.8))
    p.axhline(0.5, color="#999999", lw=0.7, ls="--")
    for i, dd in enumerate(DOMS):
        g = a[(a["set"] == "patchy") & (a["domain"] == dd)]
        draw(p, i, [g["auc_within_oracle"].to_numpy(), g["auc_within_route"].to_numpy(), g["auc_within_granite"].to_numpy()], DCOL[dd], plt)
    p.set_xticks(range(3), [f"{dd.capitalize()}\n(patchy, {((a['set'] == 'patchy') & (a['domain'] == dd)).sum():,})" for dd in DOMS])
    p.set_xlim(-0.6, 2.6)
    p.set_ylim(0.4, 0.95)
    p.set_ylabel("Presence, within-cruise AUC")
    p.legend(handles=legend_handles(plt), frameon=False, fontsize=6.5, loc="upper left", handletextpad=0.3)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"figS3_states_presence.{ext}", dpi=300)

    rows = []
    for stt in ["core", "patchy"]:
        for dd in DOMS:
            g = a[(a["set"] == stt) & (a["domain"] == dd)]
            r = {"set": stt, "domain": dd, "n": len(g)}
            for s in ("oracle", "route", "direct"):
                v = g[f"frac_{s}"]
                r[f"abund_frac_{s}"] = f"{v.median():.3f} ({v.quantile(.25):.3f}-{v.quantile(.75):.3f})"
            if stt == "patchy":
                for s, col in (("oracle", "auc_within_oracle"), ("route", "auc_within_route"), ("direct", "auc_within_granite")):
                    v = g[col]
                    r[f"auc_{s}"] = f"{v.median():.3f} ({v.quantile(.25):.3f}-{v.quantile(.75):.3f})"
            rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "figure_numbers.csv", index=False)
    print(t.to_string(index=False))
    u = a.loc[UREASE]
    print("urease frac:", {s: round(float(u[f"frac_{s}"]), 3) for s in ("oracle", "route", "direct")},
          "R2:", {s: round(float(u[f"abund_r2_{s}"]), 3) for s in ("oracle", "route", "direct")})  # fmt: skip
    for c, v in key_genera().items():
        print(c, "; ".join(f"{g.split(';')[-1]} {100 * x:.2f}" for g, x in v.items()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", nargs="+", default=["prep", "figure"], choices=["prep", "figure"])
    for part in ap.parse_args().parts:
        {"prep": prep, "figure": figure}[part]()
