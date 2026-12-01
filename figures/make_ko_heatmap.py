#!/usr/bin/env python3
"""Figure: KOs where the Granite embedding beats in-situ temperature, ties with it, or loses.

Heatmap rows are KOs in three blocks; columns are pooled R2 from the Granite
embedding (ridge), pooled R2 from in-situ temperature (spline + ridge), and their
difference. Each cruise is held out in turn (13 cruises, OSTIA-filled embeddings,
1,216 tiles). Within a block, rows are grouped by KEGG function (BRITE ko00001,
level B, merged into a few groups; a few KOs without a pathway are placed by
hand, see OVERRIDES). The right-hand column names the phylum that carries most
of the KO's genes in one example metagenome (A392013_008, "coverage0" output of
the KO pipeline), with its share.

Blocks:
  Granite clearly better   Granite R2 > 0.3, difference >= 0.15 and Granite ahead in
                           >= 10 of 13 held-out cruises; the N_GRANITE with highest Granite R2
  Both high, about equal   both R2 >= 0.6 and |difference| < 0.05; top N_SAME
  Temperature clearly better  temperature R2 > 0.3, difference <= -0.1 and temperature
                           ahead in >= 9 of 13 cruises; the N_TEMP with highest temperature R2
A KO whose better input reaches only R2 <= MIN_R2 = 0.3 is in no block, whatever the
difference. Without that floor the blocks held 360 (Granite) and 280 (temperature) KOs;
273 and 254 of them fall below it (most of the temperature ones near 0).

Inputs:  data/results/ko_temperature_all_ostia/ (scripts/test_ko_temperature.py --kos all
         --learners ridge spline --feature-sets temp embedding --embeddings-dirs
         data/embeddings_sst_l4 data/faire/embeddings_sst_l4 --save-predictions),
         data/reference/kegg_brite_ko00001.csv, data/reference/kegg_ko_list.tsv,
         --taxa: the example pipeline output's level_2_phylum_division_ko_counts.tsv
         (default: the copy kept in data/reference/example_A392013_008/)
Outputs: figures/output/ko_heatmap.png and .pdf; data/results/ko_temperature_all_ostia/
         ko_heatmap_rows.csv (the rows shown) and ko_categories.csv (every KO)

Usage:
    python figures/make_ko_heatmap.py
    python figures/make_ko_heatmap.py --columns inputs
"""

from __future__ import annotations

import argparse
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "data" / "results" / "ko_temperature_all_ostia_v2"
OUT = ROOT / "figures" / "output"

INK, MUTED, RULE, SURFACE = "#0b0b0b", "#52514e", "#d6d5d0", "#ffffff"
GRANITE, TEMP = "#2a78d6", "#c0457e"
N_GRANITE, N_SAME, N_TEMP = 28, 14, 12
N_FIELD = 16
ADDED = ROOT / "data" / "results" / "model_fields" / "added_all_kos.csv"  # scripts/added_fields_all_kos.py (R28)
FIELD_NAMES = {
    "phosphate": "+ phosphate (PISCES)", "nitrate": "+ nitrate (PISCES)", "salinity": "+ salinity (GLORYS)",
    "mixed layer, 30-day max": "+ mixed layer, 30-day max", "mixed layer": "+ mixed layer (GLORYS)",
    "chlorophyll": "+ chlorophyll (PISCES)", "oxygen": "+ oxygen (PISCES)", "silicate": "+ silicate (PISCES)",
    "sea level": "+ sea level (GLORYS)", "wind, 14-day peak": "+ wind, 14-day peak", "wind, 14-day mean": "+ wind, 14-day mean",
    "primary production": "+ primary production", "GLORYS temperature": "+ GLORYS temperature",
    "SST change, 14 days": "+ SST change, 14 days", "sea-level gradient": "+ sea-level gradient",
    "eddy kinetic energy, 30 days": "+ eddy kinetic energy", "current speed": "+ current speed",
}  # fmt: skip
MIN_R2 = 0.3  # the better input must exceed this for the 'clearly better' blocks
R2_CMAP = LinearSegmentedColormap.from_list("r2", ["#f6f5f2", "#bdbab2", "#6d6a63", "#232220"])
DIFF_CMAP = LinearSegmentedColormap.from_list("diff", [TEMP, "#f6f5f2", GRANITE])
BLUE_CMAP = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#9cc3ee", "#2a78d6", "#0c2f5c"])
# For the four-input heatmap (--cmap): a single blue hue makes 0.4 and 0.8 hard to tell apart, so the default
# runs through several hues while still getting darker (pale yellow, green, teal, blue, navy); "turbo" is the
# smooth rainbow (matplotlib's turbo), for comparison.
INPUT_CMAPS = {
    "multihue": LinearSegmentedColormap.from_list("multihue", ["#ffffe5", "#d9f0a3", "#78c679", "#1d91c0", "#253494", "#081d58"]),
    "turbo": plt.get_cmap("turbo"),
    "blue": BLUE_CMAP,
}
# --columns inputs: four predictors side by side (feature set, learner, header); the learner is
# temperature and raw satellite get a smooth curve per input (spline), as their responses bend;
# time & place ridge (best median over all KOs; its spline overfits).
INPUTS = [("embedding", "ridge", "Granite\nembedding"), ("temp", "spline", "In-situ\ntemperature"),
          ("metadata", "ridge", "Time &\nplace"), ("satellite", "spline", "Raw\nsatellite")]  # fmt: skip

# KEGG level-B categories -> display group, in priority order for KOs listed under several.
GROUPS = [
    ("Membrane transport", "Transport"),
    ("Energy metabolism", "Energy & photosynthesis"),
    ("Amino acid metabolism", "Amino acids"),
    ("Metabolism of other amino acids", "Amino acids"),
    ("Nucleotide metabolism", "Nucleotides"),
    ("Carbohydrate metabolism", "Carbohydrate, lipid & cofactors"),
    ("Lipid metabolism", "Carbohydrate, lipid & cofactors"),
    ("Metabolism of cofactors and vitamins", "Carbohydrate, lipid & cofactors"),
    ("Metabolism of terpenoids and polyketides", "Carbohydrate, lipid & cofactors"),
    ("Xenobiotics biodegradation and metabolism", "Carbohydrate, lipid & cofactors"),
    ("Translation", "DNA, RNA & protein synthesis"),
    ("Replication and repair", "DNA, RNA & protein synthesis"),
    ("Protein families: genetic information processing", "DNA, RNA & protein synthesis"),
]
GROUP_ORDER = ["Energy & photosynthesis", "Transport", "Amino acids", "Nucleotides",
               "Carbohydrate, lipid & cofactors", "DNA, RNA & protein synthesis", "Other / uncharacterised"]  # fmt: skip
OVERRIDES = {  # KOs whose KEGG placement is missing or misleading
    "K00436": "Energy & photosynthesis",  # hoxH, bidirectional hydrogenase (cyanobacterial)
    "K13991": "Energy & photosynthesis",  # puhA, bacterial photosynthetic reaction centre
    "K08928": "Energy & photosynthesis",  # pufL, bacterial photosynthetic reaction centre
    "K16090": "Transport",  # fiu, siderophore receptor (TonB-dependent uptake)
    "K14330": "Carbohydrate, lipid & cofactors",  # acyl-ACP reductase, alkane synthesis
    "K01689": "Carbohydrate, lipid & cofactors",  # enolase (glycolysis)
    "K10808": "Nucleotides",  # RRM2, ribonucleotide reductase
}
SHORT = {  # shorter descriptions for row labels
    "K07015": "Rab family protein", "K14330": "fatty aldehyde-generating acyl-ACP reductase",
    "K06893": "uncharacterised protein", "K03810": "virulence factor MviM",
}  # fmt: skip


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--taxa", type=Path, default=ROOT / "data" / "reference" / "example_A392013_008" / "level_2_phylum_division_ko_counts.tsv.gz",
                        help="level_2_phylum_division_ko_counts.tsv of the example pipeline output")  # fmt: skip
    parser.add_argument("--columns", choices=["difference", "inputs"], default="difference",
                        help="difference: Granite, temperature, their difference (ko_heatmap); inputs: Granite, temperature, "
                             "time & place, raw satellite (ko_heatmap_inputs)")  # fmt: skip
    parser.add_argument("--cmap", choices=list(INPUT_CMAPS), default="multihue",
                        help="Colour scale of the inputs heatmap (0 to 1); not multihue adds the name to the file name.")
    parser.add_argument("--main", action="store_true",
                        help="the R59 main model: read data/results/main_model/ (Granite PCs, technical variance removed), "
                             "label the column 'Granite PCs', right column = Granite PCs + temperature from the same run, "
                             "no footnote; writes ko_heatmap_main")  # fmt: skip
    parser.add_argument("--no-temp-block", action="store_true",
                        help="leave out the 'Temperature clearly better' block (paper Figure 2, 2026-11-30)")
    parser.add_argument("--name", help="output file name (without suffix); default from the options, e.g. ko_heatmap_inputs_main. "
                                        "Paper: --main --columns inputs --name figS1a_gene_by_gene_full (all four blocks)")
    parser.add_argument("--all-rows", action="store_true",
                        help="show every KO of the granite / same / temperature blocks (Supplementary Figure S1a)")
    args = parser.parse_args()
    global RESULTS, N_GRANITE, N_SAME, N_TEMP
    if args.all_rows:
        N_GRANITE = N_SAME = N_TEMP = 10_000
    if args.main:
        RESULTS = ROOT / "data" / "results" / "main_model"
    plt.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans"], "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none",
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.bf": "Arial:bold",
    })  # fmt: skip

    ko = categories()
    taxa = phylum_share(args.taxa) if args.taxa and args.taxa.exists() else pd.DataFrame(columns=["phylum", "share"])
    ko = ko.join(taxa)  # kept in ko_categories.csv; no longer drawn (one example metagenome, misleading after R22)
    scores = pd.read_csv(RESULTS / "ko_temperature.csv")
    for feature_set, learner, _ in INPUTS:
        ko[f"r2_{feature_set}"] = scores[(scores["feature_set"] == feature_set) & (scores["learner"] == learner)].set_index("ko")["r2_pooled"]
    ko.round(4).to_csv(RESULTS / "ko_categories.csv")
    added = pd.read_csv(ROOT / "data" / "results" / "main_model" / "added_fields.csv" if args.main else ADDED)  # main: R61
    added = added[(added["tiles"] == added["tiles"].max()) & ~added["variable"].str.startswith("CONTROL")]
    ko["best"] = added.drop_duplicates("ko").set_index("ko")["baseline"]  # 32 PCs + temperature spline (R28 baseline)
    if args.main:  # same run, same adjusted targets
        ko["best"] = scores[(scores["feature_set"] == "pca32_temp") & (scores["learner"] == "ridge")].set_index("ko")["r2_pooled"]
    blocks = [
        (f"Granite clearly better (R² > {MIN_R2:g})", ko[ko["category"] == "granite"].nlargest(N_GRANITE, "granite"), "granite"),
        ("Both high, about equal", ko[ko["category"] == "same"].assign(m=lambda d: d[["granite", "temp"]].mean(axis=1))
         .nlargest(N_SAME, "m"), "same"),
        (f"Temperature clearly better (R² > {MIN_R2:g})", ko[ko["category"] == "temp"].nlargest(N_TEMP, "temp"), "temp"),
    ]  # fmt: skip
    if args.no_temp_block:
        blocks = [b for b in blocks if b[2] != "temp"]
    counts = ko["category"].value_counts()

    rows = []
    for label, block, key in blocks:
        block = block.assign(group=pd.Categorical(block["group"], GROUP_ORDER, ordered=True))
        block = block.sort_values(["group", "granite" if key != "temp" else "temp"], ascending=[True, False])
        rows.append((label, key, block))
    pd.concat([b.assign(block=k) for _, k, b in rows]).round(4).to_csv(RESULTS / "ko_heatmap_rows.csv")
    if args.columns == "inputs":  # fourth block: KOs that an ocean-model field improves (R28)
        shown = set(pd.concat([b for _, _, b in rows]).index)
        hit = added[(added["gain"] >= 0.05) & (added["added"] >= MIN_R2) & (added["cruises_improved"] >= 10) & ~added["ko"].isin(shown)]
        hit = hit.sort_values("gain", ascending=False).drop_duplicates("ko")
        n_hits = len(hit)
        hit = hit.head(N_FIELD).set_index("ko")
        block = ko.loc[hit.index].assign(field_r2=hit["added"], field=hit["variable"], gain=hit["gain"], base=hit["baseline"])
        order = list(dict.fromkeys(block.sort_values("gain", ascending=False)["field"]))
        block["group"] = pd.Categorical(block["field"].map(FIELD_NAMES), [FIELD_NAMES[f] for f in order], ordered=True)
        block = block.sort_values(["group", "gain"], ascending=[True, False])
        block.round(4).to_csv(RESULTS / "ko_heatmap_field_rows.csv")
        rows.append((f"Improved by adding an ocean-model field (R² > {MIN_R2:g})", "field", block))
        counts["field"] = n_hits

    # Layout in inches: x positions of the columns, y = one unit per row.
    W = 7.5
    X_GROUP, X_BRACKET, X_LABEL = 0.10, 1.30, 3.92  # group text (left-aligned), bracket, row labels (right-aligned)
    if args.columns == "difference":
        X_CELLS, CELL = [3.98, 4.50, 5.17], 0.50  # Granite, temperature, difference
        columns = [("granite", R2_CMAP, "{:.2f}"), ("temp", R2_CMAP, "{:.2f}"), ("diff", DIFF_CMAP, "{:+.2f}")]
        headers = ["Granite\nPCs" if args.main else "Granite\nembedding", "In-situ\ntemperature", "Difference\n(G − T)"]
    else:
        X_CELLS, CELL = [3.98, 4.50, 5.02, 5.54], 0.50
        columns = [(f"r2_{f}", INPUT_CMAPS[args.cmap], "{:.2f}") for f, _, _ in INPUTS]
        headers = [h.replace("Granite\nembedding", "Granite\nPCs") if args.main else h for _, _, h in INPUTS]
    X_TAXON = X_CELLS[-1] + CELL + 0.08
    n_rows = sum(len(b) for _, _, b in rows)
    gap, sub = 2.4, 2.2  # gap before a block; extra rows for the field block's own column headers
    total = n_rows + gap * len(rows) + sub * any(k == "field" for _, k, _ in rows)
    row_h, head = 0.155, 0.55
    foot = 0.7 if args.main else 1.6 if args.columns == "inputs" else 1.3
    fig_h = total * row_h + head + foot
    fig = plt.figure(figsize=(W, fig_h))
    ax = fig.add_axes([0, foot / fig_h, 1, (total * row_h) / fig_h])
    ax.set_xlim(0, W)
    ax.set_ylim(total, 0)
    ax.axis("off")

    r2_max = 0.8 if args.columns == "difference" else 1.0
    r2_norm, diff_norm = Normalize(0, r2_max), Normalize(-0.4, 0.4)
    y = 0.0
    for label, key, block in rows:
        y += gap
        ax.text(X_GROUP, y - 0.6, label, ha="left", va="bottom", fontsize=8.5, fontweight="bold", color=INK)
        ax.text(X_CELLS[-1] + CELL, y - 0.6, f"{len(block)} shown of {int(counts.get(key, 0)):,} KOs", ha="right",
                va="bottom", fontsize=6.5, color=MUTED)  # fmt: skip
        ax.plot([X_GROUP, W - 0.1], [y - 0.1, y - 0.1], color=RULE, lw=0.5)
        if key == "field":
            for x, text in zip(X_CELLS, ["Granite\nPCs", "Granite PCs\n+ the field", "Time &\nplace", "Raw\nsatellite"] if args.main
                               else ["Granite\nembedding", "32 PCs + T\n+ the field", "Time &\nplace", "Raw\nsatellite"]):
                ax.text(x + CELL / 2, y + sub - 0.25, text, ha="center", va="bottom", fontsize=6.5, color=INK, linespacing=1.1)
            ax.text(X_TAXON, y + sub - 0.25, "Granite PCs → + the field" if args.main else "32 PCs + T → + the field", ha="left", va="bottom", fontsize=6.5, color=INK)
            y += sub
        for group, members in block.groupby("group", observed=True, sort=False):
            g0, g1 = y, y + len(members)
            ax.plot([X_BRACKET, X_BRACKET], [g0 + 0.18, g1 - 0.18], color=RULE, lw=1.2)
            text = textwrap.fill(str(group), 16) if len(members) > 1 else str(group)
            ax.text(X_GROUP, (g0 + g1) / 2, text, ha="left", va="center", fontsize=6.5, color=MUTED, linespacing=1.1)
            for _, row in members.iterrows():
                for x, (column, cmap, fmt) in zip(X_CELLS, columns):
                    value = row["field_r2"] if key == "field" and column == "r2_temp" else row[column]
                    colour = cmap((diff_norm if column == "diff" else r2_norm)(value))
                    ax.add_patch(plt.Rectangle((x + 0.015, y + 0.07), CELL - 0.03, 0.86, color=colour, lw=0))
                    dark = (0.299 * colour[0] + 0.587 * colour[1] + 0.114 * colour[2]) < 0.55
                    ax.text(x + CELL / 2, y + 0.5, fmt.format(value), ha="center", va="center", fontsize=6.3,
                            color=SURFACE if dark else INK)  # fmt: skip
                ax.text(X_LABEL, y + 0.5, rf"$\bf{{{row['gene'].replace('-', chr(0x2010))}}}$  {row['what']}", ha="right", va="center",
                        fontsize=6.5, color=INK)  # fmt: skip
                best = (f"{row['base']:.2f} → {row['field_r2']:.2f}  (+{row['gain']:.2f})" if key == "field"
                        else f"{row['best']:.2f}" if pd.notna(row.get("best")) else "")  # fmt: skip
                ax.text(X_TAXON, y + 0.5, best, ha="left", va="center", fontsize=6.3, color=MUTED)
                y += 1

    for x, text in zip(X_CELLS, headers):
        ax.text(x + CELL / 2, 0.3, text, ha="center", va="bottom", fontsize=6.8, color=INK)
    ax.text(X_CELLS[0] + CELL if args.columns == "difference" else X_CELLS[0] + 2 * CELL, -1.7, "Pooled R², cruise held out" + (", technical removed" if args.main else ""), ha="center", va="bottom", fontsize=6.5, color=MUTED)
    ax.text(X_TAXON, 0.3, "Granite PCs\n+ temperature" if args.main else "Best model so far:\n32 PCs + temperature", ha="left",
            va="bottom", fontsize=6.8, color=INK)  # fmt: skip

    key_y, key_h = (foot - 0.42) / fig_h, 0.09 / fig_h
    key_axes = [fig.add_axes([X_CELLS[0] / W, key_y, 0.85 / W, key_h])]
    key_axes[0].imshow(np.linspace(0, r2_max, 200)[None, :], aspect="auto", norm=r2_norm, extent=[0, r2_max, 0, 1],
                       cmap=R2_CMAP if args.columns == "difference" else INPUT_CMAPS[args.cmap])  # fmt: skip
    ticks = [0, 0.4, 0.8] if r2_max == 0.8 else [0, 0.5, 1.0]
    key_axes[0].set_xticks(ticks)
    key_axes[0].set_xticklabels(["≤0", *[f"{t:g}" for t in ticks[1:]]])
    key_axes[0].set_xlabel("R²", fontsize=6.5, color=MUTED, labelpad=1)
    if args.columns == "difference":
        dax = fig.add_axes([(X_CELLS[2] - 0.05) / W, key_y, (CELL + 0.4) / W, key_h])
        dax.imshow(np.linspace(-0.4, 0.4, 200)[None, :], aspect="auto", cmap=DIFF_CMAP, norm=diff_norm, extent=[-0.4, 0.4, 0, 1])
        dax.set_xticks([-0.4, 0, 0.4])
        dax.set_xticklabels(["T", "0", "Granite"])
        dax.set_xlabel("ΔR², better:", fontsize=6.5, color=MUTED, labelpad=1)
        key_axes.append(dax)
    for a in key_axes:
        a.set_yticks([])
        a.tick_params(length=2, labelsize=6.3, colors=MUTED)
        for spine in a.spines.values():
            spine.set_visible(False)

    compared = ("the embedding alone (ridge) with temperature alone (spline)." if args.columns == "difference" else
                "the embedding alone (ridge), temperature alone (spline), time & place\n(latitude, longitude, day of year; ridge) "
                "and the raw satellite values (16 OLCI band means + SST mean of the tile, rank-normalised; spline).")  # fmt: skip
    fig.text(X_GROUP / W, 0.10 / fig_h, "" if args.main else
             "Best model so far: ridge regression on 32 principal components of the OSTIA-filled Granite embedding + in-situ "
             "temperature\n(median pooled R² 0.34 on the 20-KO benchmark and 0.12 over all 3,921 KOs, cruise held out; "
             "RESULTS.md R12, R17, R28).\nThe heatmap compares " + compared
             + ("\nLast block: KOs where adding one GLORYS / PISCES field (or a recent-history summary) to 32 PCs + temperature gains "
                "≥ 0.05 R², reaches R² > 0.3\nand is better in ≥ 10 of 13 held-out cruises (R28); the second column is then "
                "32 PCs + temperature + that field. Chance (random input): 0 KOs." if args.columns == "inputs" else ""),
             ha="left", va="bottom", fontsize=6.3, color=MUTED, linespacing=1.25)  # fmt: skip
    name = "ko_heatmap" if args.columns == "difference" else "ko_heatmap_inputs"
    if args.main:
        name += "_main"
    if args.columns == "inputs" and args.cmap != "multihue":
        name += f"_{args.cmap}"
    name = args.name or name
    OUT.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{suffix}", dpi=300)
    print(f"Wrote {OUT / name}.png and .pdf; categories: " + ", ".join(f"{k} {v:,}" for k, v in counts.items()))


def categories() -> pd.DataFrame:
    scores = pd.read_csv(RESULTS / "ko_temperature.csv")
    per_cruise = pd.read_csv(RESULTS / "ko_temperature_per_cruise.csv")
    pick = {"granite": ("embedding", "ridge"), "temp": ("temp", "spline")}
    out = pd.DataFrame({k: scores[(scores["feature_set"] == f) & (scores["learner"] == l)].set_index("ko")["r2_pooled"]
                        for k, (f, l) in pick.items()})  # fmt: skip
    cruise = {k: per_cruise[(per_cruise["feature_set"] == f) & (per_cruise["learner"] == l)].set_index(["ko", "held_out"])["r2"]
              for k, (f, l) in pick.items()}  # fmt: skip
    out["cruises_granite_ahead"] = (cruise["granite"] > cruise["temp"]).groupby(level=0).sum()
    out["diff"] = out["granite"] - out["temp"]
    n = per_cruise["held_out"].nunique()
    out["category"] = np.select(
        [(out["granite"] > MIN_R2) & (out["diff"] >= 0.15) & (out["cruises_granite_ahead"] >= 10),
         (out["granite"] >= 0.6) & (out["temp"] >= 0.6) & (out["diff"].abs() < 0.05),
         (out["temp"] > MIN_R2) & (out["diff"] <= -0.1) & (out["cruises_granite_ahead"] <= n - 9)],
        ["granite", "same", "temp"], "")  # fmt: skip

    names = pd.read_csv(ROOT / "data/reference/kegg_ko_list.tsv", sep="\t", header=None, names=["ko", "name"]).set_index("ko")["name"]
    brite = pd.read_csv(ROOT / "data/reference/kegg_brite_ko00001.csv")
    brite_names = brite.drop_duplicates("ko").set_index("ko")
    out["gene"], out["what"] = zip(*[label(k, names, brite_names) for k in out.index])
    rank = {b: i for i, (b, _) in enumerate(GROUPS)}
    mapping = dict(GROUPS)
    by_ko = brite[brite["B"].isin(mapping)].assign(r=lambda d: d["B"].map(rank)).sort_values("r").drop_duplicates("ko")
    out["group"] = by_ko.set_index("ko")["B"].map(mapping).reindex(out.index).fillna("Other / uncharacterised")
    for k, g in OVERRIDES.items():
        if k in out.index:
            out.loc[k, "group"] = g
    return out


def label(ko: str, names: pd.Series, brite: pd.DataFrame) -> tuple[str, str]:
    name = names.get(ko)
    if not isinstance(name, str):
        name = ko + "; " + SHORT.get(ko, "")
    gene, _, what = name.partition(";")
    gene = gene.split(",")[0].strip().replace("_", r"\_")
    what = SHORT.get(ko, what.split("[EC")[0].strip())
    if len(what) > 46:
        what = what[:44].rstrip(" ,") + "…"
    return gene, what


def phylum_share(path: Path) -> pd.DataFrame:
    t = pd.read_csv(path, sep="\t")
    t["ko"] = t["ko"].str.replace("ko:", "", regex=False)
    t["phylum"] = t["taxon"].str.split(";").str[-1].replace({"Cyanobacteriota": "Cyanobacteria", "dsDNA viruses, no RNA stage": "dsDNA viruses"})
    t.loc[t["taxon"].str.startswith("Eukaryota"), "phylum"] = "Eukaryotes"
    g = t.groupby(["ko", "phylum"])["count"].sum()
    share = (g / g.groupby(level=0).sum()).rename("share").reset_index().sort_values("share").groupby("ko").tail(1)
    return share.set_index("ko")[["phylum", "share"]]


if __name__ == "__main__":
    main()
