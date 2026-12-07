#!/usr/bin/env python3
"""Paper Figure 1 (redo, team feedback 2026-12-07): every gene's best satellite / temperature prediction, plus case
studies (option 1), and all Granite R2 coloured by kind of function (option 2). RESULTS.md R101 addendum (Figure 1 redo).

Per KO, four held-out R2 (each cruise held out in turn, technical variance removed, pooled R2):
  route   Granite PCs -> five community-state fractions (NMF, k = 5) -> KO (Figure 2's route)
  direct  Granite PCs -> KO (ridge)
  sat     raw satellite values: 16 OLCI band means + SST, rank-normalised splines
  temp    in-situ temperature, cubic spline
Core KOs (3,933, abundance on all tiles): data/results/main_model/ko_temperature.csv (direct, sat, temp) and
  data/results/ko_composition/nmf/nmf_route_ko.csv (route, hel k = 5).
Patchy KOs (5,808, abundance where present): data/results/hurdle/hurdle_all.csv abund_r2 (direct),
  data/results/ko_composition/nmf/hurdle_nmf_route.csv (route), data/results/hurdle/patchy_inputs.csv (sat, temp;
  scripts/patchy_inputs.py).
Granite = the better of route and direct for the KO. The winner is Granite unless temperature or raw satellite beats
it by more than TIE (0.05, the "about equal" margin of the old Figure 1a); then the better of those two.

Option 1 (fig1_genes): a, b best R2 of every core / patchy KO, ranked, coloured by the winning input;
  c-e case studies (temperature ahead; pigment genes; raw satellite ahead), all four inputs per gene.
Option 2 (fig1_alt_function_types): Granite R2 of every KO, ranked and coloured by kind of function (a, b), and its
  distribution per kind (c).

Outputs: figures/output/{fig1_genes, fig1_alt_function_types}.{png,pdf}; data/results/main_model/fig1_gene_best.csv
Usage:   ~/miniforge3/bin/python3 figures/fig1_genes.py
"""

from __future__ import annotations

import sys
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_ko_heatmap import label  # noqa: E402

RES = ROOT / "data" / "results"
OUT = ROOT / "figures" / "output"
INK, MUTED, RULE = "#0b0b0b", "#52514e", "#d6d5d0"
TIE = 0.05
INPUTS = {  # key: (legend label, colour, marker)
    "route": ("Granite via community states", "#0072B2", "o"),
    "direct": ("Granite direct", "#56B4E9", "D"),
    "sat": ("Raw satellite", "#E69F00", "^"),
    "temp": ("In-situ temperature", "#c0457e", "o"),
}
PIGMENT_C = {"Photosynthesis - antenna proteins", "Carotenoid biosynthesis"}
PORPH_PREFIX = ("chl", "bch", "peb", "pcy", "por")  # chlorophyll / phycobilin genes within KEGG Porphyrin metabolism
PHYCO_PREFIX = ("cpe", "cpc", "mpe", "apc")  # phycobiliprotein genes (lower case; APC5 etc. are not)
# kinds of function for option 2 (first match wins); BRITE level B (or C for photosynthesis)
KINDS = [
    ("Photosynthesis & pigments", "#009E73"),
    ("Other energy metabolism", "#E69F00"),
    ("Transport", "#56B4E9"),
    ("Amino acids & nucleotides", "#D55E00"),
    ("Carbohydrates, lipids & cofactors", "#CC79A7"),
    ("Transcription, translation & DNA", "#0072B2"),
    ("Signalling & cellular processes", "#8C510A"),
    ("Other / uncharacterised", "#BBBBBB"),
]
KIND_B = {
    "Energy metabolism": "Other energy metabolism", "Membrane transport": "Transport",
    "Amino acid metabolism": "Amino acids & nucleotides", "Metabolism of other amino acids": "Amino acids & nucleotides",
    "Nucleotide metabolism": "Amino acids & nucleotides",
    **{b: "Carbohydrates, lipids & cofactors" for b in (
        "Carbohydrate metabolism", "Lipid metabolism", "Metabolism of cofactors and vitamins", "Glycan biosynthesis and metabolism",
        "Metabolism of terpenoids and polyketides", "Biosynthesis of other secondary metabolites", "Xenobiotics biodegradation and metabolism")},
    **{b: "Transcription, translation & DNA" for b in (
        "Transcription", "Translation", "Replication and repair", "Folding, sorting and degradation", "Chromosome",
        "Protein families: genetic information processing")},
    **{b: "Signalling & cellular processes" for b in (
        "Signal transduction", "Signaling molecules and interaction", "Cell growth and death", "Cell motility",
        "Transport and catabolism", "Cellular community - prokaryotes", "Cellular community - eukaryotes",
        "Protein families: signaling and cellular processes")},
}  # fmt: skip


def load() -> pd.DataFrame:
    t = pd.read_csv(RES / "main_model" / "ko_temperature.csv")
    t = t[t["learner"].isin(["ridge", "spline"])].pivot(index="ko", columns="feature_set", values="r2_pooled")
    core = pd.DataFrame({"direct": t["embedding"], "sat": t["satellite"], "temp": t["temp"]})
    core["route"] = pd.read_csv(RES / "ko_composition" / "nmf" / "nmf_route_ko.csv", index_col="ko")["r2_route_hel_k5"]
    core["set"] = "core"
    h = pd.read_csv(RES / "hurdle" / "hurdle_all.csv", index_col="ko")
    pi = pd.read_csv(RES / "hurdle" / "patchy_inputs.csv", index_col="ko")
    pat = pd.DataFrame({"direct": h["abund_r2"], "sat": pi["r2_sat"], "temp": pi["r2_temp"],
                        "route": pd.read_csv(RES / "ko_composition" / "nmf" / "hurdle_nmf_route.csv", index_col="ko")["abund_r2_nmf_route"]})  # fmt: skip
    pat = pat.dropna()
    pat["set"] = "patchy"
    d = pd.concat([core, pat])
    d["granite"] = d[["route", "direct"]].max(axis=1)
    other = d[["temp", "sat"]].max(axis=1)
    d["winner"] = np.where(other > d["granite"] + TIE, np.where(d["temp"] >= d["sat"], "temp", "sat"),
                           np.where(d["route"] >= d["direct"], "route", "direct"))  # fmt: skip
    d["best"] = np.where(d["winner"].isin(["route", "direct"]), d["granite"], other)
    names = pd.read_csv(ROOT / "data/reference/kegg_ko_list.tsv", sep="\t", header=None, names=["ko", "name"]).set_index("ko")["name"]
    brite = pd.read_csv(ROOT / "data/reference/kegg_brite_ko00001.csv")
    d["gene"], d["what"] = zip(*[label(k, names, None) for k in d.index])
    d["gene"] = d["gene"].str.replace("\\", "", regex=False)
    # kinds of function
    b = brite[brite["ko"].isin(d.index)]
    photo_c = b["C"].isin(PIGMENT_C | {"Photosynthesis"}) | b["C"].str.startswith("Photosynthesis proteins")
    g = d["gene"]
    porph = set(b.loc[b["C"] == "Porphyrin metabolism", "ko"])
    pig = (set(b.loc[b["C"].isin(PIGMENT_C), "ko"])
           | set(d.index[(d.index.isin(porph) & g.str.lower().str.startswith(PORPH_PREFIX)) | g.str.startswith(PHYCO_PREFIX)]))
    photo = set(b.loc[photo_c, "ko"]) | pig
    order = {k: i for i, (k, _) in enumerate(KINDS)}
    bk = b.assign(kind=b["B"].map(KIND_B)).dropna(subset=["kind"])
    bk = bk.assign(r=bk["kind"].map(order)).sort_values("r").drop_duplicates("ko").set_index("ko")["kind"]
    d["kind"] = bk.reindex(d.index).fillna("Other / uncharacterised").to_numpy()
    d.loc[d.index.isin(photo), "kind"] = "Photosynthesis & pigments"
    d["pigment"] = d.index.isin(pig)
    return d


def style():
    plt.rcParams.update({"font.family": "Arial", "font.size": 6.5, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                         "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "axes.labelcolor": INK})  # fmt: skip


def letter(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")


BINS = np.round(np.arange(0, 0.80001, 0.05), 2)


def stacked_hist(ax, s: pd.DataFrame, keys, colour_of):
    """Number of KOs per 0.05 bin of the value, stacked by colour key (in `keys` order); values <= 0 left out."""
    v = s["v"].to_numpy()
    base = np.zeros(len(BINS) - 1)
    for k in keys:
        h, _ = np.histogram(v[(s["c"] == k).to_numpy()], bins=BINS)
        ax.bar(BINS[:-1], h, width=0.05, bottom=base, align="edge", color=colour_of[k], edgecolor="white", linewidth=0.4)
        base += h
    ax.set_xlim(0, 0.8)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.axvline(0.3, color=MUTED, lw=0.6, ls=(0, (2, 2)), zorder=4)
    return base


def counts_text(ax, s, n_all, keys, lab):
    w = s.loc[s["best"] >= 0.3, "winner"].value_counts()
    lines = [f"{n_all:,} KOs ({(s['best'] <= 0).sum():,} with best R² ≤ 0 not shown)", f"R² ≥ 0.3: {(s['best'] >= 0.3).sum():,}, of which"]
    lines += [f"{lab[k]} {w.get(k, 0):,}" for k in keys]
    ax.text(0.98, 0.97, "\n".join(lines), transform=ax.transAxes, ha="right", va="top", fontsize=5.8, color=INK, linespacing=1.35)


def pick(d: pd.DataFrame, n: int, score: str) -> pd.DataFrame:
    """Top n by score, one per gene family (first three letters of the gene name), named genes first."""
    d = d.sort_values(score, ascending=False)
    got, fam = [], set()
    for tier in (0, 1):
        for k, r in d.iterrows():
            if len(got) >= n or k in got:
                continue
            f = r["gene"][:3].lower()
            if tier == 0 and (f in fam or r["gene"].startswith("K")):
                continue
            got.append(k)
            fam.add(f)
    return d.loc[got]


def dotplot(ax, rows: pd.DataFrame, xlim=(0, 0.8)):
    rows = rows.iloc[::-1]
    y = np.arange(len(rows))
    for i, (_, r) in enumerate(rows.iterrows()):
        vals = [r[k] for k in INPUTS]
        ax.plot([max(min(vals), xlim[0]), max(vals)], [i, i], color=RULE, lw=1.6, zorder=1, solid_capstyle="round")
        for k, (_, col, mk) in INPUTS.items():
            face = "white" if k == "temp" else col
            ax.scatter(max(r[k], xlim[0]), i, s=13 if mk != "D" else 10, marker=mk, facecolor=face, edgecolor=col,
                       linewidth=0.8, zorder=3 if k != "temp" else 4)
    lab = [f"{r['gene']}  " + (r["what"][:22].rstrip() + "…" if len(r["what"]) > 23 else r["what"]) + ("*" if r["set"] == "patchy" else "")
           for _, r in rows.iterrows()]
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=5.6)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlim(*xlim)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8][: int(xlim[1] / 0.2) + 1])
    for xx in (0.2, 0.4, 0.6):
        ax.axvline(xx, color=RULE, lw=0.4, zorder=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Held-out R²")


def option1(d: pd.DataFrame):
    style()
    fig = plt.figure(figsize=(7.2, 7.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.35], hspace=0.3, left=0.07, right=0.985, top=0.94, bottom=0.06)
    top = gs[0].subgridspec(1, 2, wspace=0.18)
    colour = {k: v[1] for k, v in INPUTS.items()}
    lab = {k: v[0] for k, v in INPUTS.items()}
    for j, (st, title) in enumerate((("core", "a"), ("patchy", "b"))):
        ax = fig.add_subplot(top[j])
        s = d[d["set"] == st].assign(v=lambda x: x["best"], c=lambda x: x["winner"])
        stacked_hist(ax, s, list(INPUTS), colour)
        counts_text(ax, s, len(s), list(INPUTS), lab)
        ax.set_xlabel("Best held-out R² of the gene")
        ax.set_ylabel("Genes (KOs)" if j == 0 else "")
        ax.text(0.5, 1.0, "Core genes (all tiles)" if st == "core" else "Patchy genes (where present)", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.8, color=MUTED)
        letter(ax, title, x=-0.1)
    handles = [Line2D([], [], color=c, lw=3, label=l) for l, c, _ in INPUTS.values()]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.995), fontsize=6.5,
               handlelength=1.4, columnspacing=1.6)
    bot = gs[1].subgridspec(1, 4, wspace=1.45, width_ratios=[0.01, 1, 1, 1])
    cases = [
        ("c", "Temperature ahead", pick(d[(d["winner"] == "temp") & ~d["pigment"]], 12, "temp")),
        ("d", "Pigment genes", pick(d[d["pigment"]], 12, "best")),
        ("e", "Raw satellite ahead", pick(d[(d["winner"] == "sat") & ~d["pigment"]], 12, "sat")),
    ]
    for j, (L, title, rows) in enumerate(cases):
        ax = fig.add_subplot(bot[j + 1])
        dotplot(ax, rows)
        letter(ax, L, x=-1.3, y=1.01)
        ax.text(-1.22, 1.01, title, transform=ax.transAxes, ha="left", va="bottom", fontsize=6.8, color=MUTED)
        rows.assign(panel=L).to_csv(RES / "main_model" / f"fig1_case_{L}.csv")
    mk = [Line2D([], [], marker=m, ls="", markerfacecolor="white" if k == "temp" else c, markeredgecolor=c, markersize=4, label=l)
          for k, (l, c, m) in INPUTS.items()]
    mk.append(Line2D([], [], ls="", label="* patchy gene, scored where present"))
    fig.legend(handles=mk, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.005), fontsize=6.3,
               handletextpad=0.3, columnspacing=1.6)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_genes.{ext}", dpi=300)
    plt.close(fig)


def option2(d: pd.DataFrame):
    style()
    fig = plt.figure(figsize=(7.2, 6.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.15], hspace=0.38, left=0.06, right=0.985, top=0.89, bottom=0.09)
    top = gs[0].subgridspec(1, 2, wspace=0.18)
    colour = dict(KINDS)
    for j, st in enumerate(("core", "patchy")):
        ax = fig.add_subplot(top[j])
        s = d[d["set"] == st].assign(v=lambda x: x["granite"], c=lambda x: x["kind"])
        stacked_hist(ax, s, [k for k, _ in KINDS], colour)
        ax.set_xlabel("Granite held-out R² of the gene")
        ax.set_ylabel("Genes (KOs)" if j == 0 else "")
        ax.text(0.5, 1.0, "Core genes (all tiles)" if st == "core" else "Patchy genes (where present)", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.8, color=MUTED)
        letter(ax, "ab"[j], x=-0.1)
    fig.legend(handles=[Patch(color=c, label=k) for k, c in KINDS], loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 1.0), fontsize=6.3, handlelength=1.0, columnspacing=1.4)
    # c: distribution per kind, core and patchy side by side
    ax = fig.add_subplot(gs[1])
    rng = np.random.default_rng(0)
    stats = []
    for i, (k, c) in enumerate(KINDS):
        for o, st in ((-0.18, "core"), (0.18, "patchy")):
            v = d.loc[(d["kind"] == k) & (d["set"] == st), "granite"].to_numpy()
            x = i + o + rng.uniform(-0.13, 0.13, len(v))
            ax.scatter(x, np.clip(v, -0.2, None), s=1.2, color=c, alpha=0.45 if st == "core" else 0.25, lw=0, rasterized=True)
            q = np.percentile(v, [25, 50, 75])
            ax.plot([i + o - 0.15, i + o + 0.15], [q[1], q[1]], color=INK, lw=1.0)
            ax.plot([i + o, i + o], [q[0], q[2]], color=INK, lw=0.6)
            stats.append({"kind": k, "set": st, "n": len(v), "median": q[1], "q25": q[0], "q75": q[2], "share_ge_0.3": (v >= 0.3).mean()})
            ax.text(i + o, -0.255, f"{len(v):,}", ha="center", va="top", fontsize=5, color=MUTED)
    ax.set_xticks(range(len(KINDS)))
    ax.set_xticklabels([textwrap.fill(k, 17) for k, _ in KINDS], fontsize=6)
    ax.tick_params(axis="x", length=0, pad=10)
    ax.set_ylim(-0.3, 0.8)
    ax.axhline(0, color=RULE, lw=0.5, zorder=0)
    ax.set_ylabel("Granite held-out R²")
    ax.text(0.0, 1.0, "Left of each pair: core genes; right: patchy genes (where present). Bar: median and IQR; numbers: KOs",
            transform=ax.transAxes, fontsize=5.8, color=MUTED, va="bottom")
    letter(ax, "c", x=-0.04)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_alt_function_types.{ext}", dpi=300)
    plt.close(fig)
    return pd.DataFrame(stats)


TRANSECT = "A13.5-2024"  # held-out meridional section, as Figure 2d
CASES3 = [("c", "K05377", "Pigment: phycoerythrin (cpeB)"),
          ("d", "K02999", "Eukaryotic transcription: RPA1"),
          ("e", "K02040", "Phosphate uptake: pstS")]  # fmt: skip


def scatter(ax, x: pd.DataFrame):
    lo = -0.2
    ax.plot([lo, 0.8], [lo, 0.8], color=MUTED, lw=0.6, zorder=1)
    ax.plot([lo, 0.8], [lo - TIE, 0.8 - TIE], color=MUTED, lw=0.5, ls=(0, (2, 2)), zorder=1)
    other = x[["temp", "sat"]].max(axis=1)
    for k in ("route", "direct", "sat", "temp"):
        m = (x["winner"] == k).to_numpy()
        ax.scatter(other[m].clip(lower=lo), x.loc[m, "granite"].clip(lower=lo), s=3, c=INPUTS[k][1], alpha=0.55, lw=0,
                   rasterized=True, zorder=3 if k in ("sat", "temp") else 2)
    ax.set_xlim(lo, 0.8)
    ax.set_ylim(lo, 0.8)
    ax.set_aspect("equal")
    ax.set_xticks([-0.2, 0, 0.2, 0.4, 0.6, 0.8])
    ax.set_yticks([-0.2, 0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel("Best of temperature and raw satellite (R²)")


def transect(ax, z, meta, ko, d):
    j = list(z["ko"]).index(ko)
    m = (z["cruise"] == TRANSECT)
    lat = meta.loc[m, "lat"].to_numpy()
    o, p = z["observed"][m, j], z["predicted"][m, j]
    mu = o.mean()
    o, p = o - mu, p - mu
    r = np.corrcoef(o, p)[0, 1]
    ax.scatter(lat, o, s=4, color="#9a9994", lw=0, alpha=0.7, zorder=2)
    b = np.floor(lat / 2) * 2 + 1
    g = pd.DataFrame({"b": b, "o": o, "p": p}).groupby("b").mean()
    ax.plot(g.index, g["o"], color=INK, lw=1.2, zorder=3, label="Observed")
    ax.plot(g.index, g["p"], color=INPUTS["route"][1], lw=1.4, ls=(0, (3, 1.5)), zorder=4, label="Predicted from Granite")
    ax.axhline(0, color=RULE, lw=0.5, zorder=0)
    ax.set_xlabel("Latitude (°)")
    ax.text(0.03, 0.97, f"r = {r:.2f}", transform=ax.transAxes, ha="left", va="top", fontsize=6.3, color=INK)
    return r


def option3(d: pd.DataFrame):
    style()
    z = np.load(RES / "main_model" / "predictions_clr_all_granite_cv.npz", allow_pickle=True)
    meta = pd.read_csv(RES / "ko_composition" / "nmf" / "tile_meta.csv", index_col=0)
    assert (meta["cruise"].to_numpy() == z["cruise"]).all()
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.45, 1], hspace=0.42, left=0.08, right=0.985, top=0.93, bottom=0.08)
    top = gs[0].subgridspec(1, 2, wspace=0.25)
    for j, st in enumerate(("core", "patchy")):
        ax = fig.add_subplot(top[j])
        scatter(ax, d[d["set"] == st])
        ax.set_ylabel("Granite (R²)" if j == 0 else "")
        ax.text(0.5, 1.02, "Core genes (all tiles)" if st == "core" else "Patchy genes (where present)", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.8, color=MUTED)
        letter(ax, "ab"[j], x=-0.14)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=l, markersize=4) for l, c, _ in INPUTS.values()],
               loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.0), fontsize=6.5, columnspacing=1.6)
    bot = gs[1].subgridspec(1, 3, wspace=0.3)
    rs = {}
    for j, (L, ko, title) in enumerate(CASES3):
        ax = fig.add_subplot(bot[j])
        rs[ko] = transect(ax, z, meta, ko, d)
        ax.set_ylabel("Abundance (centred log ratio)" if j == 0 else "")
        ax.text(0.0, 1.03, title, transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5, color=MUTED)
        letter(ax, L, x=-0.08, y=1.03)
        if j == 0:
            ax.legend(loc="lower left", frameon=False, fontsize=5.8, handlelength=2.2)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_v3.{ext}", dpi=300)
    plt.close(fig)
    return rs


def main():
    d = load()
    d.round(4).to_csv(RES / "main_model" / "fig1_gene_best.csv")
    option1(d)
    st = option2(d)
    print('option 3 transect r:', option3(d))
    st.round(3).to_csv(RES / "main_model" / "fig1_kind_stats.csv", index=False)
    pd.set_option("display.width", 200)
    for s in ("core", "patchy"):
        x = d[d["set"] == s]
        print(f"\n{s}: n {len(x)}; winner counts {x['winner'].value_counts().to_dict()}")
        for t in (0.1, 0.2, 0.3, 0.5):
            print(f"  best >= {t}: {(x['best'] >= t).sum()} {x.loc[x['best'] >= t, 'winner'].value_counts().to_dict()}")
        print(f"  route > direct {(x['route'] > x['direct']).mean():.3f}; median route-direct {(x['route'] - x['direct']).median():.4f}; "
              f"median route {x['route'].median():.3f} direct {x['direct'].median():.3f} granite(max) {x['granite'].median():.3f} "
              f"sat {x['sat'].median():.3f} temp {x['temp'].median():.3f}; best<=0 {(x['best'] <= 0).sum()}")
    print(st.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
