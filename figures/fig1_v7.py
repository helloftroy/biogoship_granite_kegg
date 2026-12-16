#!/usr/bin/env python3
"""Figure 1 draft v7 (RESULTS.md R101 addendum part 6): as v6, with a and b as binned bars instead of scatters.

a, b  Core and patchy KOs binned by their best skill (the highest R2 / ceiling of Granite via community states,
      in-situ temperature and raw satellite; bins of 0.1, with < 0 as the bottom row); each bar's length is the number
      of KOs in the bin, split by the input that scores highest (no margin, as v6).
c     (only with --with-c) the coverage curve of v6.
d, e  as v6: category x read domain heatmap; carrier strips.

Variants written: fig1_v7 (a, b and c in the top row), fig1_v7_noc (a, b only, wider) and fig1_v8 (the chosen
2026-12-15 layout: a, b bars, c carrier strips; heatmap dropped, its numbers in the results text).
Inputs: as figures/fig1_v6.py.
Outputs: figures/output/fig1_v7.{png,pdf}, fig1_v7_noc.{png,pdf}, fig1_v8.{png,pdf}; data/results/main_model/fig1_v7_bins.csv
Usage:   OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 figures/fig1_v7.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig1_genes import INK, MUTED, OUT, RES, ROOT, letter, style  # noqa: E402
from fig1_v6 import GRAN, SAT, TEMP, core_table, coverage, heat, heatmap, strips  # noqa: E402

GREY = "#c9c8c3"
EDGES = np.round(np.arange(0, 1.01, 0.1), 1)
ORDER = (("granite", GRAN), ("temp", TEMP), ("sat", SAT))


def bins(x: pd.DataFrame) -> pd.DataFrame:
    """Counts per best-skill bin and winning input. x: route, temp, sat, ceiling per KO."""
    f = x[["route", "temp", "sat"]].div(x["ceiling"], axis=0)
    other = f[["temp", "sat"]].max(axis=1)
    win = np.where(f["route"] >= other, "granite", np.where(f["temp"] >= f["sat"], "temp", "sat"))
    best = f.max(axis=1).clip(upper=1.0)
    labels = ["< 0"] + [f"{int(a * 100)}–{int(b * 100)}%" for a, b in zip(EDGES[:-1], EDGES[1:])]
    k = np.where(best < 0, 0, np.minimum(np.floor(best * 10).astype(int), 9) + 1)
    t = pd.crosstab(pd.Categorical(np.array(labels)[k], categories=labels), pd.Series(win, name="winner"), dropna=False)
    return t.reindex(columns=[o[0] for o in ORDER], fill_value=0)


def pct(s: pd.Series) -> dict:
    """Shares in % rounded by largest remainder, so they sum to 100."""
    raw = 100 * s / s.sum()
    pc = np.floor(raw).astype(int)
    for k in (raw - pc).sort_values(ascending=False).index[: 100 - pc.sum()]:
        pc[k] += 1
    return pc.to_dict()


def binned(ax, t: pd.DataFrame):
    y = np.arange(len(t))
    left = np.zeros(len(t))
    neg = t.index == "< 0"  # no input beats the mean: the winner there is only the least bad, so the row is grey
    for k, c in ORDER:
        v = np.where(neg, 0, t[k].to_numpy())
        ax.barh(y, v, left=left, height=0.72, color=c, edgecolor="white", linewidth=0.4)
        left += v
    nneg = t.loc["< 0"].sum()
    ax.barh(y[neg], [nneg], height=0.72, color=GREY, edgecolor="white", linewidth=0.4)
    left[neg] = nneg
    xmax = left.max()
    for yi, n, g, isneg in zip(y, left, t["granite"], neg):
        lab = f"{int(n):,}  (none above 0)" if isneg else (f"{int(n):,}  ({100 * g / n:.0f}% Granite)" if n >= 20 else f"{int(n):,}")
        ax.text(n + xmax * 0.02, yi, lab, va="center", ha="left", fontsize=5.4, color=MUTED if isneg else INK)
    ax.set_yticks(y)
    ax.set_yticklabels(t.index, fontsize=6)
    ax.set_ylim(-0.6, len(t) - 0.4)
    ax.set_xlim(0, xmax * 1.55)
    ax.set_xlabel("Number of genes")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    s = t[t.index != "< 0"].sum()
    pc = pct(s)
    ax.text(0.98, 0.97, f"Genes with skill above 0 ({int(s.sum()):,}):\nGranite highest {pc['granite']}%\n"
            f"temperature {pc['temp']}%, raw satellite {pc['sat']}%", transform=ax.transAxes, ha="right", va="top",
            fontsize=5.6, color=INK, linespacing=1.3)


def build(best, d, hm, sets, names, with_c: bool, tag: str):
    fig = plt.figure(figsize=(7.2, 7.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.45], hspace=0.36, left=0.09, right=0.985, top=0.93, bottom=0.08)
    r1 = gs[0].subgridspec(1, 3 if with_c else 2, wspace=0.5 if with_c else 0.32)
    tabs = {}
    for j, st in enumerate(("core", "patchy")):
        ax = fig.add_subplot(r1[j])
        tabs[st] = bins(best[best["set"] == st])
        binned(ax, tabs[st])
        ax.set_ylabel("Best R² / ceiling of the gene" if j == 0 else "")
        ax.text(0.5, 1.02, "Core genes (all tiles)" if st == "core" else "Patchy genes (where present)", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.6, color=MUTED)
        letter(ax, "ab"[j], x=-0.3 if with_c else -0.2)
    if with_c:
        ax = fig.add_subplot(r1[2])
        coverage(ax, d)
        letter(ax, "c", x=-0.26)
    fig.legend(handles=[Patch(color=c, label=l) for l, c in (("Granite via community states highest", GRAN),
                        ("In-situ temperature highest", TEMP), ("Raw satellite highest", SAT), ("No input above 0", GREY))],
               loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.995), fontsize=6.3, columnspacing=1.5,
               handlelength=1.2, handleheight=0.8)  # fmt: skip
    r2 = gs[1].subgridspec(1, 4, wspace=0.0, width_ratios=[0.36, 0.62, 0.62, 0.9])
    ax = fig.add_subplot(r2[1])
    heatmap(ax, hm)
    letter(ax, "d" if with_c else "c", x=-0.62, y=1.04)
    ax = fig.add_subplot(r2[3])
    strips(ax, d, sets)
    letter(ax, "e" if with_c else "d", x=-0.62, y=1.04)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_{tag}.{ext}", dpi=300)
    plt.close(fig)
    return tabs


def build_final(best, d, sets):
    """fig1_v8: a, b binned bars; c carrier strips (the category x domain heatmap dropped, its numbers in the text)."""
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.05], hspace=0.34, left=0.09, right=0.985, top=0.92, bottom=0.08)
    r1 = gs[0].subgridspec(1, 2, wspace=0.32)
    for j, st in enumerate(("core", "patchy")):
        ax = fig.add_subplot(r1[j])
        binned(ax, bins(best[best["set"] == st]))
        ax.set_ylabel("Best R² / ceiling of the gene" if j == 0 else "")
        ax.text(0.5, 1.02, "Core genes (all tiles)" if st == "core" else "Patchy genes (where present)", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.6, color=MUTED)
        letter(ax, "ab"[j], x=-0.2)
    fig.legend(handles=[Patch(color=c, label=l) for l, c in (("Granite via community states highest", GRAN),
                        ("In-situ temperature highest", TEMP), ("Raw satellite highest", SAT), ("No input above 0", GREY))],
               loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.995), fontsize=6.3, columnspacing=1.5,
               handlelength=1.2, handleheight=0.8)  # fmt: skip
    r2 = gs[1].subgridspec(1, 3, wspace=0.0, width_ratios=[0.42, 1.0, 0.25])
    ax = fig.add_subplot(r2[1])
    st = strips(ax, d, sets)
    letter(ax, "c", x=-0.42, y=1.04)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_v8.{ext}", dpi=300)
    plt.close(fig)
    return st


def main():
    style()
    brite = pd.read_csv(ROOT / "data/reference/kegg_brite_ko00001.csv")
    best = pd.read_csv(RES / "main_model" / "fig1_gene_best.csv", index_col="ko")
    d = core_table()
    hc = pd.read_csv(RES / "ko_composition" / "hurdle_composition.csv", index_col="ko")["abund_ceiling"]
    best["ceiling"] = np.where(best["set"] == "core", d["ceiling"].reindex(best.index), hc.reindex(best.index))
    best = best[best["ceiling"].notna()].copy()
    best["ceiling"] = best["ceiling"].clip(lower=0.1)
    hm = heat(d, brite)
    names = pd.read_csv(ROOT / "data/reference/kegg_ko_list.tsv", sep="\t", header=None, names=["ko", "name"]).set_index("ko")["name"]
    sets = {"pigment": set(best.index[(best["set"] == "core") & best["pigment"]]),
            "ribosome": set(brite.loc[(brite["B"] == "Translation") & brite["C"].str.contains("Ribosome", na=False), "ko"])}  # fmt: skip
    tabs = build(best, d, hm, sets, names, True, "v7")
    build(best, d, hm, sets, names, False, "v7_noc")
    build_final(best, d, sets)
    out = pd.concat({k: v.assign(total=v.sum(axis=1)) for k, v in tabs.items()}, names=["set", "bin"])
    out.to_csv(RES / "main_model" / "fig1_v7_bins.csv")
    print(out.to_string())


if __name__ == "__main__":
    main()
