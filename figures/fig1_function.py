#!/usr/bin/env python3
"""Paper Figure 1: what the satellite predicts, gene by gene (a) and by kind of function (b). RESULTS.md R100.

a  Shortened gene-by-gene heatmap (main model, R59/R71). Three blocks, as in the full version (Supplementary
   Figure S1a, figures/make_ko_heatmap.py --main --columns inputs):
     Granite clearly better / Both high, about equal / Temperature clearly better.
   Each block shows ceil(SHARE * n) of its n KOs (SHARE = 0.3), so the blocks keep their relative sizes. Within a block the rows are
   shared out over the BRITE function groups in proportion to the group's KO count (largest remainder), and within a
   group the KOs are taken by R2 (Granite R2 for the first block, the mean of Granite and temperature for the second,
   temperature R2 for the third), skipping near-duplicates first (a second subunit of the same gene family, i.e. the
   same first three letters of the gene name) and unnamed K numbers, so more pathways are shown.
   The ocean-model-field block of the full version is left out (it is covered by the case studies, Figure 3).
b  KEGG BRITE level-B categories with >= 15 KOs: R2 / ceiling, median and IQR (Granite PCs) and median (temperature),
   from data/results/main_model/category_predictability.csv (scripts/module_predictability.py; the full version
   with the KEGG modules is Supplementary Figure S1b).

Inputs:  data/results/main_model/{ko_categories.csv, ko_temperature.csv, category_predictability.csv}
Outputs: figures/output/fig1_function.png/pdf; data/results/main_model/fig1_rows.csv (the KOs shown)
Usage:   ~/miniforge3/bin/python3 figures/fig1_function.py
"""

from __future__ import annotations

import re
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize

ROOT = Path(__file__).resolve().parents[1]
MM = ROOT / "data" / "results" / "main_model"
OUT = ROOT / "figures" / "output"
INK, MUTED, RULE = "#0b0b0b", "#52514e", "#d6d5d0"
BLUE, MAG = "#0072B2", "#c0457e"
SHARE = 0.3  # share of each block shown (R100: 0.5; R101: 0.3 at the user's request)
CMAP = LinearSegmentedColormap.from_list("multihue", ["#ffffe5", "#d9f0a3", "#78c679", "#1d91c0", "#253494", "#081d58"])
COLS = [("r2_embedding", "Granite\nPCs"), ("r2_temp", "In-situ\ntemp."), ("r2_metadata", "Time &\nplace"),
        ("r2_satellite", "Raw\nsatellite")]  # fmt: skip
BLOCKS = [("granite", "Granite clearly better"), ("same", "Both high, about equal"), ("temp", "Temperature clearly better")]
GROUP_ORDER = ["Energy & photosynthesis", "Transport", "Amino acids", "Nucleotides", "Carbohydrate, lipid & cofactors",
               "DNA, RNA & protein synthesis", "Other / uncharacterised"]  # fmt: skip
GROUP_SHORT = {  # single-row groups get one line, so they must fit the 0.68 in group column
    "Energy & photosynthesis": "Energy & photosynthesis", "Carbohydrate, lipid & cofactors": "Carbohydrates, lipids, cofactors",
    "DNA, RNA & protein synthesis": "DNA, RNA & protein", "Other / uncharacterised": "Other",
}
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
}


def pick(block: pd.DataFrame, n_show: int, score: str) -> pd.DataFrame:
    """Share n_show rows over the groups by largest remainder, then take KOs by score, avoiding near-duplicates."""
    counts = block["group"].value_counts()
    quota = n_show * counts / counts.sum()
    take = np.floor(quota).astype(int)
    for g in (quota - take).sort_values(ascending=False).index[: n_show - take.sum()]:
        take[g] += 1
    chosen, prefixes = [], set()
    for g in counts.index:
        members = block[block["group"] == g].sort_values(score, ascending=False)
        got = []
        for tier in (0, 1):  # tier 0: named and a new gene family; tier 1: the rest, by score
            for k, row in members.iterrows():
                if len(got) >= take[g] or k in got:
                    continue
                gene = row["gene"].replace("\\", "")
                fam = gene[:3].lower()
                if tier == 0 and (re.fullmatch(r"K\d{5}", gene) or fam in prefixes):
                    continue
                got.append(k)
                prefixes.add(fam)
        chosen += got
    return block.loc[chosen]


def main() -> None:
    plt.rcParams.update({"font.family": "Arial", "font.size": 6.5, "pdf.fonttype": 42, "mathtext.fontset": "custom",
                         "mathtext.rm": "Arial", "mathtext.bf": "Arial:bold"})  # fmt: skip
    ko = pd.read_csv(MM / "ko_categories.csv", index_col=0)
    sc = pd.read_csv(MM / "ko_temperature.csv")
    ko["best"] = sc[(sc["feature_set"] == "pca32_temp") & (sc["learner"] == "ridge")].set_index("ko")["r2_pooled"]
    ko["mean_gt"] = ko[["granite", "temp"]].mean(axis=1)
    score = {"granite": "granite", "same": "mean_gt", "temp": "temp"}
    rows = []
    for key, label in BLOCKS:
        block = ko[ko["category"] == key]
        n = len(block)
        shown = pick(block, int(np.ceil(SHARE * n - 1e-9)), score[key])
        shown = shown.assign(group=pd.Categorical(shown["group"], GROUP_ORDER, ordered=True), block=key)
        shown = shown.sort_values(["group", score[key]], ascending=[True, False])
        rows.append((label, key, n, shown))
    pd.concat([b for *_, b in rows]).round(4).to_csv(MM / "fig1_rows.csv")
    rb = pd.read_csv(MM / "category_predictability.csv").sort_values("median")

    # ---- layout (inches) ----
    W = 8.2
    n_rows = sum(len(b) for *_, b in rows)
    gap, rh = 2.0, 0.16  # rows before a block (its title); row height
    total = n_rows + gap * len(rows)
    top, bottom = 0.62, 0.42
    H = top + total * rh + bottom
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, bottom / H, 4.62 / W, total * rh / H])
    ax.set_xlim(0, 4.62)
    ax.set_ylim(total, 0)
    ax.axis("off")
    X_GROUP, X_BRACKET, X_LABEL = 0.04, 0.80, 2.64
    CELL = 0.36
    X_CELLS = [2.68 + i * CELL for i in range(4)]
    X_BEST = X_CELLS[-1] + CELL + 0.06
    norm = Normalize(0, 1)
    y = 0.0
    for label, key, n, block in rows:
        y += gap
        ax.text(X_GROUP, y - 0.45, label, ha="left", va="bottom", fontsize=7.5, fontweight="bold", color=INK)
        ax.text(X_CELLS[-1] + CELL, y - 0.45, f"{len(block)} of {n} KOs", ha="right", va="bottom", fontsize=6, color=MUTED)
        ax.plot([X_GROUP, 4.6], [y - 0.1, y - 0.1], color=RULE, lw=0.5)
        for group, members in block.groupby("group", observed=True, sort=False):
            g0, g1 = y, y + len(members)
            ax.plot([X_BRACKET, X_BRACKET], [g0 + 0.15, g1 - 0.15], color=RULE, lw=1.0)
            name = GROUP_SHORT.get(str(group), str(group))
            single_long = len(members) == 1 and len(name) > 16  # one row: two tight lines in a smaller size
            text = textwrap.fill(name, 17 if single_long else 15) if len(members) > 1 or single_long else name
            ax.text(X_GROUP, (g0 + g1) / 2, text, ha="left", va="center", fontsize=5.2 if single_long else 6, color=MUTED,
                    linespacing=0.95 if single_long else 1.05)  # fmt: skip
            for _, row in members.iterrows():
                for x, (col, _) in zip(X_CELLS, COLS):
                    v = row[col]
                    c = CMAP(norm(v))
                    ax.add_patch(plt.Rectangle((x + 0.012, y + 0.07), CELL - 0.024, 0.86, color=c, lw=0))
                    dark = (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) < 0.55
                    ax.text(x + CELL / 2, y + 0.5, f"{v:.2f}", ha="center", va="center", fontsize=5.6,
                            color="white" if dark else INK)  # fmt: skip
                what = row["what"] if len(row["what"]) <= 34 else row["what"][:33].rstrip(" ,/…") + "…"
                ax.text(X_LABEL, y + 0.5, rf"$\bf{{{row['gene'].replace('-', chr(0x2010))}}}$  {what}", ha="right", va="center", fontsize=6, color=INK)
                ax.text(X_BEST, y + 0.5, f"{row['best']:.2f}", ha="left", va="center", fontsize=5.6, color=MUTED)
                y += 1
    for x, (_, h) in zip(X_CELLS, COLS):
        ax.text(x + CELL / 2, -0.1, h, ha="center", va="bottom", fontsize=6, color=INK, linespacing=1.05)
    ax.text(X_BEST, -0.1, "Granite\n+ temp.", ha="left", va="bottom", fontsize=6, color=INK, linespacing=1.05)
    ax.text(X_CELLS[0] + 2 * CELL, -2.2, "Pooled held-out R²", ha="center", va="bottom", fontsize=6, color=MUTED)
    ax.text(X_GROUP, -2.2, "a", ha="left", va="bottom", fontsize=9, fontweight="bold")
    key = fig.add_axes([X_CELLS[0] / W, 0.2 / H, 4 * CELL / W, 0.07 / H])
    key.imshow(np.linspace(0, 1, 200)[None, :], aspect="auto", cmap=CMAP, norm=norm, extent=[0, 1, 0, 1])
    key.set_xticks([0, 0.5, 1])
    key.set_xticklabels(["≤0", "0.5", "1"])
    key.set_yticks([])
    key.tick_params(length=2, labelsize=5.6, colors=MUTED, pad=1)
    for s in key.spines.values():
        s.set_visible(False)

    # ---- b: BRITE level-B categories ----
    bx0, bw = 6.2, 1.9
    nb = len(rb)
    b_top, b_bottom = H - top + 0.4 * rh, 0.5  # b spans the full height of a (column headers to colour key)
    bh = b_top - b_bottom
    bx = fig.add_axes([bx0 / W, b_bottom / H, bw / W, bh / H])
    yy = np.arange(nb)
    lo, hi = -0.1, 0.6
    bx.hlines(yy, rb["q25"].clip(lo, hi), rb["q75"].clip(lo, hi), color=BLUE, alpha=0.3, lw=2.6, zorder=2)
    bx.scatter(rb["median"].clip(lo, hi), yy, s=11, color=BLUE, zorder=3, lw=0, label="Granite PCs (median, IQR)")
    bx.scatter(rb["median_temp"].clip(lo, hi), yy, s=10, facecolor="white", edgecolor=MAG, lw=0.7, zorder=3,
               label="In-situ temperature (median)")  # fmt: skip
    bx.set_yticks(yy)
    bx.set_yticklabels([f"{SHORT_B.get(k, k)} ({n})" for k, n in zip(rb["category"], rb["kos"])], fontsize=5.8)
    bx.set_ylim(-0.6, nb - 0.4)
    bx.set_xlim(lo, hi)
    bx.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    bx.set_xticklabels(["0", "", "0.2", "", "0.4", "", "0.6"])
    bx.axvline(0, color="#cccccc", lw=0.5, zorder=1)
    for s in ("top", "right"):
        bx.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        bx.spines[s].set_linewidth(0.5)
    bx.tick_params(length=2, width=0.5, labelsize=5.8, pad=1.5)
    bx.set_xlabel("Held-out R² as a share of the ceiling", fontsize=6, labelpad=2)
    bx.legend(frameon=False, fontsize=5.8, loc="lower right", bbox_to_anchor=(1.0, 1.005), ncol=2, handletextpad=0.2,
              borderaxespad=0.2, columnspacing=1.0)  # fmt: skip
    fig.text(4.66 / W, (H - top + 2.2 * rh) / H, "b", ha="left", va="bottom", fontsize=9, fontweight="bold")
    OUT.mkdir(parents=True, exist_ok=True)
    for suf in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_function.{suf}", dpi=300)
    for label, key, n, block in rows:
        print(f"{label}: {len(block)} of {n}: " + ", ".join(block["gene"].str.replace("\\", "", regex=False)))


if __name__ == "__main__":
    main()
