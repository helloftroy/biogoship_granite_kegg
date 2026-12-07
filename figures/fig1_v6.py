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
Outputs: figures/output/fig1_v4.{png,pdf}; data/results/main_model/fig1_v6_{coverage,grouping,heatmap,transects}.csv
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
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig1_genes import INK, MUTED, OUT, RES, ROOT, RULE, letter, style  # noqa: E402

GRAN, SAT, TEMP, PLACE = "#0072B2", "#E69F00", "#c0457e", "#8a8984"
MIN_N = 10
TRANSECT = "A13.5-2024"
CMAP = LinearSegmentedColormap.from_list("seq", ["#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"])
HEAT_EDGES = [-1, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 1]  # discrete steps, finer where most cells fall
HEAT_NORM = BoundaryNorm(HEAT_EDGES, 256)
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
    d["skill"] = (d["route"] / d["ceiling"]).clip(-1, 1)  # share of ceiling (v6, as v4; v5 used plain R2)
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
    """x: route, temp, sat and ceiling per KO; both axes as share of the KO's ceiling."""
    lo, hi = -0.25, 1.0
    f = x[["route", "temp", "sat"]].div(x["ceiling"], axis=0)
    other = f[["temp", "sat"]].max(axis=1)
    win = np.where(f["route"] >= other, "granite", np.where(f["temp"] >= f["sat"], "temp", "sat"))
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=0.6, zorder=1)
    for k, c in (("granite", GRAN), ("sat", SAT), ("temp", TEMP)):
        m = win == k
        ax.scatter(other[m].clip(lo, hi), f.loc[m, "route"].clip(lo, hi), s=2.5, c=c, alpha=0.5, lw=0, rasterized=True,
                   zorder=2 if k == "granite" else 3)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ticks = [0, 0.25, 0.5, 0.75, 1.0]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel("Temperature or raw satellite\n(R² / ceiling)")
    n = len(x)
    raw = {k: 100 * (win == k).sum() / n for k in ("granite", "temp", "sat")}
    pc = {k: int(np.floor(v)) for k, v in raw.items()}  # largest remainder, so the three shown shares sum to 100
    for k in sorted(raw, key=lambda k: raw[k] - pc[k], reverse=True)[: 100 - sum(pc.values())]:
        pc[k] += 1
    ax.text(0.03, 0.97, f"Granite higher\n{pc['granite']}% of genes", transform=ax.transAxes, ha="left", va="top", fontsize=6,
            color=GRAN, linespacing=1.25)
    ax.text(0.97, 0.03, f"Temperature higher {pc['temp']}%\nRaw satellite higher {pc['sat']}%", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6, color=INK, linespacing=1.25)
    return {"n": n, "pct_granite": 100 * (win == "granite").mean(), "pct_temp": 100 * (win == "temp").mean(),
            "pct_sat": 100 * (win == "sat").mean()}


def coverage(ax, d: pd.DataFrame) -> pd.DataFrame:
    xs = np.linspace(0, 1, 201)
    rows = {}
    for k, lab, c in (("route", "Granite via community states", GRAN), ("sat", "Raw satellite", SAT),
                      ("temp", "In-situ temperature", TEMP), ("place", "Time & place", PLACE)):  # fmt: skip
        f = (d[k] / d["ceiling"]).to_numpy()
        ax.plot(xs, [(f >= x).mean() * 100 for x in xs], color=c, lw=1.4, label=lab, ls="-" if k != "place" else (0, (3, 1.5)))
        rows[k] = {t: (f >= t).mean() * 100 for t in (0.1, 0.25, 0.5, 0.75)}
    ax.axvline(0.25, color=RULE, lw=0.6, zorder=0)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 100)
    ax.set_xlabel("R² / ceiling of the gene")
    ax.set_ylabel("Core genes reaching at least this (%)")
    ax.legend(frameon=False, fontsize=5.6, loc="upper right", handlelength=1.8)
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
            ax.add_patch(plt.Rectangle((j, i), 1, 1, color=CMAP(HEAT_NORM(v) / 255), lw=0))
            ax.text(j + 0.5, i + 0.5, f"{v:.2f}", ha="center", va="center", fontsize=5, color="white" if v >= 0.30 else INK)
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
    ax.barh(y, 100 * gr["cv_r2"].clip(lower=0), color=cols, height=0.6)
    for yy, v in zip(y, gr["cv_r2"]):
        ax.text(100 * max(v, 0) + 0.5, yy, f"{100 * v:.0f}%", va="center", fontsize=5.8, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(gr["grouping"], fontsize=6)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, max(35, 100 * gr["cv_r2"].max() * 1.2))
    ax.set_xlabel("How much of the gene-to-gene differences in\nR² / ceiling the grouping accounts for (%)")
    ax.spines["left"].set_visible(False)


STRIP_BLOCKS = [
    ("Pigment genes", "pigment", [("Prochlorococcus", "Prochlorococcus"), ("Synechococcus", "Parasynechococcus"),
                                  ("Heterotrophic bacteria", None)]),
    ("Ribosomal proteins", "ribosome", [("Micromonas (green alga)", "Micromonas"), ("Marine Group II archaea", "MGIIa"),
                                        ("Pelagibacter (SAR11)", "Pelagibacter"), ("Prochlorococcus", "Prochlorococcus")]),
]  # fmt: skip


def strips(ax, d: pd.DataFrame, sets: dict) -> pd.DataFrame:
    """One row per carrier genus, one dot per KO (x = Granite R2 / ceiling), within two functions."""
    rng = np.random.default_rng(1)
    rows, labels, y, out = [], [], 0.0, []
    heads = []
    for title, key, carriers in STRIP_BLOCKS:
        heads.append((y, title))
        y += 1.0
        kos = d.loc[d.index.isin(sets[key])]
        named = [m for _, m in carriers if m]
        for lab, match in carriers:
            if match:
                sel = kos[kos["genus"].fillna("").str.contains(match)]
            else:
                sel = kos[~kos["genus"].fillna("").str.contains("|".join(named))]
            v = sel["skill"].to_numpy()
            ax.scatter(np.clip(v, -0.25, 1), y + rng.uniform(-0.18, 0.18, len(v)), s=9, color=INK, alpha=0.55, lw=0, zorder=3)
            ax.plot([np.median(v)] * 2, [y - 0.32, y + 0.32], color=GRAN, lw=1.6, zorder=4)
            labels.append((y, f"{lab} ({len(v)})"))
            out += [{"function": title, "carrier": lab, "ko": k, "gene": "", "skill": s} for k, s in sel["skill"].items()]
            y += 1.0
        y += 0.5
    for yy, lab in labels:
        ax.text(-0.3, yy, lab, ha="right", va="center", fontsize=6, color=INK)
    for yy, title in heads:
        ax.text(-0.3, yy, title, ha="right", va="center", fontsize=6.5, fontweight="bold", color=INK)
    ax.set_ylim(y - 0.5, -0.6)
    ax.set_xlim(-0.25, 1.0)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.axvline(0, color=RULE, lw=0.5, zorder=0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel("Granite via community states (R² / ceiling)")
    return pd.DataFrame(out)


def supp_bars(gr: pd.DataFrame):
    fig, ax = plt.subplots(figsize=(3.6, 2.4))
    fig.subplots_adjust(left=0.38, right=0.95, top=0.95, bottom=0.24)
    bars(ax, gr)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"figS8_predictability_groupings.{ext}", dpi=300)
    plt.close(fig)


def main():
    style()
    brite = pd.read_csv(ROOT / "data/reference/kegg_brite_ko00001.csv")
    best = pd.read_csv(RES / "main_model" / "fig1_gene_best.csv", index_col="ko")
    d = core_table()
    hc = pd.read_csv(RES / "ko_composition" / "hurdle_composition.csv", index_col="ko")["abund_ceiling"]
    best["ceiling"] = np.where(best["set"] == "core", d["ceiling"].reindex(best.index), hc.reindex(best.index))
    n_pat = (best["set"] == "patchy").sum()
    best = best[best["ceiling"].notna()].copy()
    best["ceiling"] = best["ceiling"].clip(lower=0.1)
    print(f"patchy KOs with a ceiling: {(best['set'] == 'patchy').sum()} of {n_pat}")
    gr = groupings(d, brite)
    hm = heat(d, brite)
    names = pd.read_csv(ROOT / "data/reference/kegg_ko_list.tsv", sep="\t", header=None, names=["ko", "name"]).set_index("ko")["name"]
    sets = {"pigment": set(best.index[(best["set"] == "core") & best["pigment"]]),
            "ribosome": set(brite.loc[(brite["B"] == "Translation") & brite["C"].str.contains("Ribosome", na=False), "ko"])}  # fmt: skip

    fig = plt.figure(figsize=(7.2, 7.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.45], hspace=0.36, left=0.07, right=0.985, top=0.93, bottom=0.08)
    r1 = gs[0].subgridspec(1, 3, wspace=0.42)
    sc = {}
    for j, st in enumerate(("core", "patchy")):
        ax = fig.add_subplot(r1[j])
        sc[st] = scatter(ax, best[best["set"] == st])
        ax.set_ylabel("Granite via community states\n(R² / ceiling)" if j == 0 else "")
        ax.text(0.5, 1.02, "Core genes (all tiles)" if st == "core" else "Patchy genes (where present)", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.6, color=MUTED)
        letter(ax, "ab"[j], x=-0.2)
    ax = fig.add_subplot(r1[2])
    cov = coverage(ax, d)
    letter(ax, "c", x=-0.22)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=l, markersize=4) for l, c in
                        (("Granite via community states", GRAN), ("Raw satellite", SAT), ("In-situ temperature", TEMP))],
               loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.36, 0.995), fontsize=6.3, columnspacing=1.5)  # fmt: skip
    r2 = gs[1].subgridspec(1, 4, wspace=0.0, width_ratios=[0.36, 0.62, 0.62, 0.9])
    ax = fig.add_subplot(r2[1])
    heatmap(ax, hm)
    letter(ax, "d", x=-0.62, y=1.04)
    ax = fig.add_subplot(r2[3])
    st = strips(ax, d, sets)
    st["gene"] = names.reindex(st["ko"]).str.split(";").str[0].to_numpy()
    letter(ax, "e", x=-0.62, y=1.04)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_v6.{ext}", dpi=300)
    plt.close(fig)

    mm = RES / "main_model"
    cov.round(2).to_csv(mm / "fig1_v6_coverage.csv")
    gr.round(4).to_csv(mm / "fig1_v6_grouping.csv", index=False)
    hm.round(4).to_csv(mm / "fig1_v6_heatmap.csv", index=False)
    st.round(4).to_csv(mm / "fig1_v6_strips.csv", index=False)
    supp_bars(gr)
    pd.set_option("display.width", 200)
    print("scatter:", pd.DataFrame(sc).round(1).to_string())
    print("coverage (% of core KOs with R2/ceiling >= x):\n", cov.round(1).to_string())
    print("groupings:\n", gr.round(3).to_string(index=False))
    print("heatmap:\n", hm.pivot(index="B", columns="domain", values="median").round(2).to_string())
    print(hm.pivot(index="B", columns="domain", values="size").to_string())
    print(st.groupby(["function", "carrier"], sort=False)["skill"].describe()[["count", "min", "50%", "max"]].round(2).to_string())


if __name__ == "__main__":
    main()
