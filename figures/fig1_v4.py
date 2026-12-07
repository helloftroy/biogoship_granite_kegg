#!/usr/bin/env python3
"""Figure 1 draft v4 (RESULTS.md R101 addendum part 3): Granite via the community states only.

a, b  Per KO, Granite R2 (community-state route, k = 5) against the better of in-situ temperature and raw satellite,
      core and patchy KOs; colour = the highest of the three (no margin); shares per region printed in the panel.
c     Coverage: share of the 3,933 core KOs whose held-out R2 reaches at least a given share of the KO's ceiling, per
      input (Granite route, raw satellite, temperature, time & place).
d     KEGG BRITE level-B category x read domain: median share of ceiling (Granite route), cells with < MIN_N KOs grey.
e     What explains which genes are predictable: cross-validated R2 of per-KO skill (share of ceiling) on each grouping.
f, g  Held-out community-state-route predictions along A13.5-2024 (the Figure 2d section) for two gene groups,
      averaged over the group's KOs: pigment genes and eukaryotic transcription genes.

Inputs: data/results/main_model/{fig1_gene_best.csv (figures/fig1_genes.py), ko_temperature.csv, ko_ceiling.csv,
        predictions_clr_all_route_cv.npz (scripts/route_predictions.py)}; ko_composition/nmf/{nmf_route_ko.csv, tile_meta.csv};
        ko_domain/ko_domain_reads.csv; ko_carrier/ko_carrier.csv; ko_composition/ko_composition.csv; KEGG BRITE ko00001.
Outputs: figures/output/fig1_v4.{png,pdf}; data/results/main_model/fig1_v4_{coverage,grouping,heatmap,transects}.csv
Usage:   OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 figures/fig1_v4.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig1_genes import INK, MUTED, OUT, RES, ROOT, RULE, letter, style  # noqa: E402

GRAN, SAT, TEMP, PLACE = "#0072B2", "#E69F00", "#c0457e", "#8a8984"
MIN_N = 10
TRANSECT = "A13.5-2024"
CMAP = LinearSegmentedColormap.from_list("seq", ["#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"])
SHORT_B = {
    "Biosynthesis of other secondary metabolites": "Other secondary metabolites",
    "Xenobiotics biodegradation and metabolism": "Xenobiotics degradation",
    "Metabolism of terpenoids and polyketides": "Terpenoids and polyketides",
    "Metabolism of cofactors and vitamins": "Cofactors and vitamins",
    "Metabolism of other amino acids": "Other amino acids",
    "Glycan biosynthesis and metabolism": "Glycan metabolism",
    "Cellular community - eukaryotes": "Cellular community, eukaryotes",
    "Cellular community - prokaryotes": "Cellular community, prokaryotes",
    "Signaling molecules and interaction": "Signalling molecules",
    "Folding, sorting and degradation": "Folding, sorting, degradation",
}  # fmt: skip


def core_table() -> pd.DataFrame:
    t = pd.read_csv(RES / "main_model" / "ko_temperature.csv")
    t = t[t["learner"].isin(["ridge", "spline"])].pivot(index="ko", columns="feature_set", values="r2_pooled")
    r = pd.read_csv(RES / "ko_composition" / "nmf" / "nmf_route_ko.csv", index_col="ko")
    d = pd.DataFrame({"route": r["r2_route_hel_k5"], "sat": t["satellite"], "temp": t["temp"], "place": t["metadata"],
                      "domain": r["domain"], "ceiling": r["ceiling"].clip(lower=0.1)})  # fmt: skip
    d["skill"] = (d["route"] / d["ceiling"]).clip(-1, 1)
    d["phylum"] = pd.read_csv(RES / "ko_carrier" / "ko_carrier.csv", index_col="ko")["carrier"]
    d["genus"] = pd.read_csv(RES / "ko_composition" / "ko_composition.csv", index_col="ko")["carrier"]
    return d


def multihot(members: pd.Series, index, min_n=MIN_N) -> np.ndarray:
    """members: KO -> level (repeated index for multi-membership). Levels with < min_n KOs pooled as 'other'."""
    m = members[members.index.isin(index)]
    n = m.groupby(m).size()
    m = m.where(m.map(n) >= min_n, "other")
    X = pd.crosstab(m.index, m).reindex(index).fillna(0).clip(upper=1)
    X["none"] = (X.sum(1) == 0).astype(float)
    return X.to_numpy(float)


def cv_r2(X, y, reps=5):
    out = []
    for rep in range(reps):
        p = np.empty_like(y)
        for tr, te in KFold(10, shuffle=True, random_state=rep).split(X):
            p[te] = Ridge(alpha=1.0).fit(X[tr], y[tr]).predict(X[te])
        out.append(1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    return float(np.mean(out)), float(np.std(out))


def groupings(d: pd.DataFrame, brite: pd.DataFrame) -> pd.DataFrame:
    idx = d.index
    b = brite[brite["ko"].isin(idx)]
    one = lambda s: s.dropna()  # noqa: E731
    G = {
        "KEGG category (BRITE B)": multihot(b.set_index("ko")["B"], idx),
        "KEGG pathway (BRITE C)": multihot(b.set_index("ko")["C"], idx),
        "Read domain": multihot(one(d["domain"]), idx, 1),
        "Carrier phylum": multihot(one(d["phylum"]), idx),
        "Carrier genus": multihot(one(d["genus"]), idx),
    }
    G["Domain + KEGG category"] = np.hstack([G["Read domain"], G["KEGG category (BRITE B)"]])
    y = d["skill"].to_numpy()
    rows = []
    for k, X in G.items():
        m, s = cv_r2(X, y)
        rows.append({"grouping": k, "cv_r2": m, "cv_sd": s, "columns": X.shape[1]})
    return pd.DataFrame(rows)


def heat(d: pd.DataFrame, brite: pd.DataFrame) -> pd.DataFrame:
    cats = pd.read_csv(RES / "main_model" / "category_predictability.csv")["category"]
    b = brite[brite["ko"].isin(d.index) & brite["B"].isin(cats)].drop_duplicates(["ko", "B"])
    x = b.join(d[["domain", "skill"]], on="ko")
    g = x.groupby(["B", "domain"])["skill"].agg(["median", "size"]).reset_index()
    allm = x.groupby("B")["skill"].median()
    g["order"] = g["B"].map(allm)
    return g


def scatter(ax, x: pd.DataFrame):
    lo = -0.2
    other = x[["temp", "sat"]].max(axis=1)
    win = np.where(x["route"] >= other, "granite", np.where(x["temp"] >= x["sat"], "temp", "sat"))
    ax.plot([lo, 0.8], [lo, 0.8], color=MUTED, lw=0.6, zorder=1)
    for k, c in (("granite", GRAN), ("sat", SAT), ("temp", TEMP)):
        m = win == k
        ax.scatter(other[m].clip(lower=lo), x.loc[m, "route"].clip(lower=lo), s=2.5, c=c, alpha=0.5, lw=0, rasterized=True,
                   zorder=2 if k == "granite" else 3)
    ax.set_xlim(lo, 0.8)
    ax.set_ylim(lo, 0.8)
    ax.set_aspect("equal")
    ticks = [-0.2, 0, 0.2, 0.4, 0.6, 0.8]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel("Temperature or raw satellite,\nwhichever is higher (R²)")
    n = len(x)
    pc = {k: 100 * (win == k).sum() / n for k in ("granite", "temp", "sat")}
    top = (x[["route", "temp", "sat"]].max(axis=1) >= 0.3).to_numpy()
    pt = {k: 100 * ((win == k) & top).sum() / top.sum() for k in ("granite", "temp", "sat")}
    ax.text(0.03, 0.97, f"Granite higher\n{pc['granite']:.0f}% of genes\n({pt['granite']:.0f}% of genes with R² ≥ 0.3)",
            transform=ax.transAxes, ha="left", va="top", fontsize=5.8, color=GRAN, linespacing=1.25)
    ax.text(0.97, 0.03, f"Temperature higher {pc['temp']:.0f}% ({pt['temp']:.0f}%)\nRaw satellite higher {pc['sat']:.0f}% ({pt['sat']:.0f}%)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.8, color=INK, linespacing=1.25)
    return {"n": n, **{f"pct_{k}": v for k, v in pc.items()}, "n_ge_0.3": int(top.sum()), **{f"pct_{k}_ge_0.3": v for k, v in pt.items()}}


def coverage(ax, d: pd.DataFrame) -> pd.DataFrame:
    xs = np.linspace(0, 1, 201)
    rows = {}
    for k, lab, c in (("route", "Granite", GRAN), ("sat", "Raw satellite", SAT), ("temp", "In-situ temperature", TEMP),
                      ("place", "Time & place", PLACE)):  # fmt: skip
        f = (d[k] / d["ceiling"]).to_numpy()
        y = [(f >= x).mean() * 100 for x in xs]
        ax.plot(xs, y, color=c, lw=1.4, label=lab, ls="-" if k != "place" else (0, (3, 1.5)))
        rows[k] = {t: (f >= t).mean() * 100 for t in (0.1, 0.25, 0.5, 0.75)}
    ax.axvline(0.25, color=RULE, lw=0.6, zorder=0)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Share of the gene's predictable variance\ncaptured (R² / ceiling)")
    ax.set_ylabel("Core genes reaching it (%)")
    ax.legend(frameon=False, fontsize=5.8, loc="upper right", handlelength=1.8)
    return pd.DataFrame(rows).T


def heatmap(ax, g: pd.DataFrame):
    rows = g.drop_duplicates("B").sort_values("order", ascending=False)["B"].tolist()
    cols = ["eukaryotic", "mixed", "prokaryotic"]
    M = g.pivot(index="B", columns="domain", values="median").reindex(index=rows, columns=cols)
    N = g.pivot(index="B", columns="domain", values="size").reindex(index=rows, columns=cols).fillna(0)
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            v, n = M.at[r, c], N.at[r, c]
            if n < MIN_N or np.isnan(v):
                ax.add_patch(plt.Rectangle((j, i), 1, 1, color="#ebeae6", lw=0))
                ax.text(j + 0.5, i + 0.5, f"n={int(n)}" if n else "", ha="center", va="center", fontsize=4.5, color="#a3a29d")
                continue
            ax.add_patch(plt.Rectangle((j, i), 1, 1, color=CMAP(np.clip(v / 0.6, 0, 1)), lw=0))
            ax.text(j + 0.5, i + 0.5, f"{v:.2f}", ha="center", va="center", fontsize=5, color="white" if v > 0.33 else INK)
    for j in range(4):
        ax.axvline(j, color="white", lw=1)
    for i in range(len(rows) + 1):
        ax.axhline(i, color="white", lw=0.6)
    ax.set_xlim(0, 3)
    ax.set_ylim(len(rows), 0)
    ax.set_xticks(np.arange(3) + 0.5)
    ax.set_xticklabels(["Eukaryotic", "Mixed", "Prokaryotic"], fontsize=6)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels([SHORT_B.get(r, r) for r in rows], fontsize=5.6)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def bars(ax, gr: pd.DataFrame):
    gr = gr.sort_values("cv_r2")
    y = np.arange(len(gr))
    cols = ["#5f5e5a" if "KEGG" in k and "+" not in k else GRAN for k in gr["grouping"]]
    ax.barh(y, gr["cv_r2"].clip(lower=0), color=cols, height=0.6)
    for yy, v in zip(y, gr["cv_r2"]):
        ax.text(max(v, 0) + 0.005, yy, f"{v:.2f}", va="center", fontsize=5.8, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(gr["grouping"], fontsize=6)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, max(0.35, gr["cv_r2"].max() * 1.2))
    ax.set_xlabel("Variance in gene skill explained\n(cross-validated R²)")
    ax.spines["left"].set_visible(False)


def transect(ax, z, meta, kos, label):
    idx = [list(z["ko"]).index(k) for k in kos]
    m = z["cruise"] == TRANSECT
    lat = meta.loc[m, "lat"].to_numpy()
    o = z["observed"][m][:, idx].mean(1)
    p = z["predicted"][m][:, idx].mean(1)
    mu = o.mean()
    o, p = o - mu, p - mu
    r = np.corrcoef(o, p)[0, 1]
    ax.scatter(lat, o, s=4, color="#9a9994", lw=0, alpha=0.7, zorder=2)
    b = np.floor(lat / 2) * 2 + 1
    g = pd.DataFrame({"b": b, "o": o, "p": p}).groupby("b").mean()
    ax.plot(g.index, g["o"], color=INK, lw=1.2, zorder=3, label="Observed")
    ax.plot(g.index, g["p"], color=GRAN, lw=1.4, ls=(0, (3, 1.5)), zorder=4, label="Predicted from Granite")
    ax.axhline(0, color=RULE, lw=0.5, zorder=0)
    ax.set_xlabel("Latitude (°), A13.5-2024 (held out)")
    left = o[lat < np.median(lat)].mean() < 0  # put the label where the curve is not
    ax.text(0.03 if left else 0.97, 0.97, f"{len(kos)} genes, r = {r:.2f}", transform=ax.transAxes, ha="left" if left else "right",
            va="top", fontsize=6, color=INK)
    ax.text(0.0, 1.03, label, transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5, color=MUTED)
    return r


def group_r_all(z, kos):
    idx = [list(z["ko"]).index(k) for k in kos]
    o, p, cr = z["observed"][:, idx].mean(1), z["predicted"][:, idx].mean(1), z["cruise"]
    out = {c: np.corrcoef(o[cr == c], p[cr == c])[0, 1] for c in np.unique(cr)}
    out["all tiles"] = np.corrcoef(o, p)[0, 1]
    return out


def main():
    style()
    brite = pd.read_csv(ROOT / "data/reference/kegg_brite_ko00001.csv")
    best = pd.read_csv(RES / "main_model" / "fig1_gene_best.csv", index_col="ko")
    d = core_table()
    gr = groupings(d, brite)
    hm = heat(d, brite)
    z = np.load(RES / "main_model" / "predictions_clr_all_route_cv.npz", allow_pickle=True)
    meta = pd.read_csv(RES / "ko_composition" / "nmf" / "tile_meta.csv", index_col=0)
    assert (meta["cruise"].to_numpy() == z["cruise"]).all()
    core_best = best[best["set"] == "core"]
    pig = core_best.index[core_best["pigment"]].tolist()
    tx = set(brite.loc[brite["B"] == "Transcription", "ko"])
    euk_tx = [k for k in d.index if k in tx and d.at[k, "domain"] == "eukaryotic"]

    fig = plt.figure(figsize=(7.2, 9.6))
    gs = fig.add_gridspec(3, 1, height_ratios=[1, 1.45, 0.8], hspace=0.42, left=0.07, right=0.985, top=0.95, bottom=0.06)
    r1 = gs[0].subgridspec(1, 3, wspace=0.42)
    sc = {}
    for j, st in enumerate(("core", "patchy")):
        ax = fig.add_subplot(r1[j])
        sc[st] = scatter(ax, best[best["set"] == st])
        ax.set_ylabel("Granite via community states (R²)" if j == 0 else "")
        ax.text(0.5, 1.02, "Core genes (all tiles)" if st == "core" else "Patchy genes (where present)", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.6, color=MUTED)
        letter(ax, "ab"[j], x=-0.2)
    ax = fig.add_subplot(r1[2])
    cov = coverage(ax, d)
    letter(ax, "c", x=-0.22)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=l, markersize=4) for l, c in
                        (("Granite via community states", GRAN), ("Raw satellite", SAT), ("In-situ temperature", TEMP))],
               loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.36, 0.995), fontsize=6.3, columnspacing=1.5)  # fmt: skip
    r2 = gs[1].subgridspec(1, 4, wspace=0.0, width_ratios=[0.36, 0.62, 0.5, 1.0])
    ax = fig.add_subplot(r2[1])
    heatmap(ax, hm)
    letter(ax, "d", x=-0.62, y=1.04)
    ax = fig.add_subplot(r2[3])
    bars(ax, gr)
    letter(ax, "e", x=-0.36, y=1.04)
    r3 = gs[2].subgridspec(1, 2, wspace=0.25)
    tr = {}
    for j, (kos, lab) in enumerate(((pig, "Pigment genes (phycobilins, chlorophyll, carotenoids)"),
                                    (euk_tx, "Eukaryotic transcription genes"))):  # fmt: skip
        ax = fig.add_subplot(r3[j])
        tr[lab] = transect(ax, z, meta, kos, lab)
        ax.set_ylabel("Abundance (centred log ratio)" if j == 0 else "")
        letter(ax, "fg"[j], x=-0.1, y=1.03)
        if j == 0:
            ax.legend(loc="lower right", frameon=False, fontsize=5.8, handlelength=2.2)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_v4.{ext}", dpi=300)
    plt.close(fig)

    mm = RES / "main_model"
    cov.round(2).to_csv(mm / "fig1_v4_coverage.csv")
    gr.round(4).to_csv(mm / "fig1_v4_grouping.csv", index=False)
    hm.round(4).to_csv(mm / "fig1_v4_heatmap.csv", index=False)
    rall = pd.DataFrame({"pigment": group_r_all(z, pig), "euk_transcription": group_r_all(z, euk_tx)})
    rall.round(3).to_csv(mm / "fig1_v4_transects.csv")
    pd.set_option("display.width", 200)
    print("scatter:", pd.DataFrame(sc).round(1).to_string())
    print("coverage (% of core KOs >= share of ceiling):\n", cov.round(1).to_string())
    print("groupings:\n", gr.round(3).to_string(index=False))
    print("heatmap:\n", hm.pivot(index="B", columns="domain", values="median").round(2).to_string())
    print(hm.pivot(index="B", columns="domain", values="size").to_string())
    print("group sizes: pigment", len(pig), "euk transcription", len(euk_tx))
    print("group r per cruise:\n", rall.round(2).to_string())


if __name__ == "__main__":
    main()
