#!/usr/bin/env python3
"""Figure: the joint community states (R93/R95) across datasets.

a  per dataset, one bar of total composition: the share the eight joint states reproduce (1 - mean Hellinger residual),
   split by each state's mean fraction, and the share they do not reproduce (grey)
b  sample locations: Bio-GO-SHIP tiles and the external datasets
c  per external dataset and joint state, the offset (mean observed - Granite-predicted fraction) for the 80 harmonization
   runs as submitted (20 M pairs) and cut to Bio-GO-SHIP depth (9.6 M pairs; ~3.6 M pairs = Bio-GO-SHIP KO counts)
   (RESULTS.md R103)
d  KO R2 on the rest of a dataset against the number of local samples added (RESULTS.md R94)

Inputs: data/results/joint_nmf/{dataset_summary.csv, map_points.csv} (scripts/joint_states_summary.py),
data/results/harmonize/state_offsets.csv (scripts/harmonize_results.py), data/results/few_shot/summary.csv
(scripts/few_shot_external.py)
Outputs: figures/output/fig4_external_datasets.png / .pdf
Usage: ~/miniforge3/bin/python3 scripts/joint_states_figure.py
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "figures"), str(REPO / "scripts")]
from make_cruise_line import LAND_FILL, land_rings  # noqa: E402
from state_names import NAME_K8, WRAP_K8  # noqa: E402

RES = REPO / "data" / "results" / "joint_nmf"
OUT = REPO / "figures" / "output"
INK, MUTED, GREY = "#222222", "#666666", "#c9c8c3"
# the five Bio-GO-SHIP states (colours as community_states), then the three new coastal states
COLS = {"c4": "#D55E00", "c5": "#E69F00", "c1": "#CC79A7", "c3": "#56B4E9", "c2": "#0072B2", "c7": "#009E73", "c6": "#AA9A1E",
        "c8": "#8C510A"}  # fmt: skip
STATES = [(c, NAME_K8[c], col) for c, col in COLS.items()]  # names: scripts/state_names.py (R95 addendum)
DATASETS = [("Bio-GO-SHIP", "Bio-GO-SHIP"), ("Tara Pacific", "Tara Pacific"), ("EMO BON", "EMO BON"),
            ("Monterey Bay", "JGI Monterey Bay"), ("JGI other sites", "JGI other sites")]  # fmt: skip
# map markers per dataset: shape, size, colour (dataset identity; shapes keep them apart from the state colours in a)
MARK = {"Tara Pacific": ("^", 9, "#6A3D9A"), "EMO BON": ("s", 8, "#E31A1C"), "Monterey Bay": ("*", 45, "#1A1A1A"),
        "JGI other sites": ("D", 9, "#1F78B4")}  # fmt: skip


HARM = [("Tara Pacific", "Tara Pacific", (-0.07, 0.07), [-0.05, 0, 0.05]),
        ("EMO BON 0.2-3", "EMO BON 0.2–3 µm", (-0.16, 0.2), [-0.1, 0, 0.1]),
        ("Monterey Bay", "Monterey Bay", (-0.16, 0.76), [0, 0.3, 0.6])]  # fmt: skip
SHORT = WRAP_K8  # two-line names for the tight panels (d, S7)
FS = REPO / "data" / "results" / "few_shot"


def supp_harmonization():
    """Supplementary Figure S7: a state offsets as sequenced and cut to Bio-GO-SHIP depth (R103); b KO counts per pair."""
    off = pd.read_csv(REPO / "data" / "results" / "harmonize" / "state_offsets.csv").set_index(["dataset", "version"])
    runs = pd.read_csv(REPO / "data" / "results" / "harmonize" / "runs.csv")
    fig = plt.figure(figsize=(7.2, 3.0))
    x0, w, gap, y0, h = 0.165, 0.11, 0.022, 0.17, 0.66
    n = len(STATES)
    for j, (key, lab, lim, ticks) in enumerate(HARM):
        ax = fig.add_axes([x0 + j * (w + gap), y0, w, h])
        ax.axvline(0, color=GREY, lw=0.8, zorder=1)
        for i, (c, name, col) in enumerate(STATES):
            y = n - 1 - i
            ax.axhline(y, color="#eeeeec", lw=0.5, zorder=0)
            ax.scatter(off.loc[(key, "original"), c], y, s=30, color=col, lw=0, zorder=3)
            ax.scatter(off.loc[(key, "p"), c], y, s=58, facecolor="none", edgecolor=INK, lw=0.7, zorder=4)
            ax.scatter(off.loc[(key, "d"), c], y, s=26, marker="x", color=INK, lw=0.7, zorder=5)
            if j == 0:
                ax.text(lim[0] - 0.012 * (lim[1] - lim[0]) - 0.01, y, SHORT[c], ha="right", va="center", fontsize=6, color=INK,
                        linespacing=0.95)  # fmt: skip
        ax.set_xlim(*lim)
        ax.set_ylim(-0.6, n - 0.4)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{t:g}".replace("-", "−") for t in ticks])
        ax.tick_params(labelsize=6.5, length=2.5)
        ax.set_title(lab, fontsize=7, color=INK, pad=3)
        if j == 1:
            ax.set_xlabel("Offset: observed − predicted state fraction", fontsize=7)
    h1 = plt.Line2D([], [], marker="o", ls="", color="#888888", ms=5)
    h2 = plt.Line2D([], [], marker="o", ls="", mfc="none", mec=INK, ms=6.5, mew=0.7)
    h3 = plt.Line2D([], [], marker="x", ls="", color=INK, ms=4.5, mew=0.7)
    fig.legend([h1, h2, h3], ["As sequenced (20 M pairs)", "Cut to 9.6 M pairs", "Cut to 3.6 M pairs"], loc="upper left",
               bbox_to_anchor=(0.12, 0.995), ncol=3, fontsize=6.5, frameon=False, handletextpad=0.2, columnspacing=0.9)  # fmt: skip
    fig.text(0.005, 0.95, "a", fontsize=10, fontweight="bold")
    # b: KO counts per read pair
    b = fig.add_axes([0.66, y0, 0.32, h])
    sets = [("tara_pacific", "Tara Pacific"), ("emo_bon", "EMO BON 0.2–3 µm"), ("jgi_flinkstrom", "Monterey Bay")]
    vers = [("original", "o", "#888888", "full"), ("p", "o", "none", "none"), ("d", "x", INK, "full")]
    for k, (st, lab) in enumerate(sets):
        for m, (v, mk, fc, _) in enumerate(vers):
            r = runs[(runs["set"] == st) & (runs["version"] == v)]
            xs = np.log10(r["pairs_after_trim"] / 1e6)
            if mk == "x":
                b.scatter(xs, r["ko_per_pair"], s=10, marker="x", color=INK, lw=0.5, alpha=0.6)
            else:
                b.scatter(xs, r["ko_per_pair"], s=12, facecolor=fc, edgecolor=INK if fc == "none" else "none", lw=0.5, alpha=0.6)
    bgs = pd.read_csv(REPO / "data" / "results" / "processing_check" / "libraries.csv")
    import glob

    sm = pd.DataFrame([pd.read_csv(f, sep="\t").iloc[0] for f in glob.glob(str(REPO / "data/external/biogoship_check/mapping/*/summary.tsv"))])
    sm = sm.merge(bgs[["run", "ko_counts_ours_cov50"]], on="run")
    b.scatter(np.log10(sm["pairs_after_trim"] / 1e6), sm["ko_counts_ours_cov50"] / sm["pairs_after_trim"], s=22, marker="D",
              facecolor="#D55E00", edgecolor="white", lw=0.4, zorder=4)  # fmt: skip
    b.set_xticks(np.log10([2, 5, 10, 20]))
    b.set_xticklabels(["2", "5", "10", "20"])
    b.set_xlabel("Read pairs after trimming (M)", fontsize=7)
    b.set_ylabel("KO counts per read pair", fontsize=7)
    b.set_ylim(0, 1.05)
    b.tick_params(labelsize=6.5, length=2.5)
    hb = plt.Line2D([], [], marker="D", ls="", mfc="#D55E00", mec="white", ms=4.5)
    b.legend([h1, h2, h3, hb], ["External, as sequenced", "External, cut to 9.6 M", "External, cut to 3.6 M", "Bio-GO-SHIP (16 libraries)"],
             loc="lower right", fontsize=6, frameon=False, handletextpad=0.2)  # fmt: skip
    fig.text(0.6, 0.95, "b", fontsize=10, fontweight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"figS7_harmonization.{ext}", dpi=300)
    plt.close(fig)


# c: community-state (joint k = 8) R2 on the other samples against local samples added (R94, extended R105)
CURVES = [("Tara Pacific", "Tara Pacific", "pooled x10 + offset", 60), ("EMO BON", "EMO BON", "pooled x10 + offset", 20),
          ("Monterey Bay", "Monterey Bay", "BGS + local ridge", 30)]  # fmt: skip
METHODS = [("pooled x10 + offset", "Granite, refitted with the local samples", INK, "-"),
           ("BGS + local ridge", "Granite + local model of the residuals", "#0072B2", "-"),
           ("local mean (null)", "Mean of the local samples (no satellite)", "#8a8984", "--")]  # fmt: skip
BGS_WITHIN = 0.516  # Bio-GO-SHIP leave-cruise-out state R2 within cruises, pooled over the 8 states (R105)


def panel_c(fig):
    s = pd.read_csv(FS / "extended_summary.csv")
    s = s[s["target"] == "states"]
    s0 = pd.read_csv(FS / "summary.csv")
    x0, gap, y0, h = 0.085, 0.012, 0.085, 0.27
    widths = [0.17, 0.105, 0.115]
    lo, hi = -1.0, 0.65
    for j, (design, lab, _, nmax) in enumerate(CURVES):
        ax = fig.add_axes([x0 + sum(widths[:j]) + j * gap, y0, widths[j], h])
        ax.axhline(0, color=GREY, lw=0.8, zorder=1)
        ax.axhline(BGS_WITHIN, color="#D55E00", lw=0.9, ls=":", zorder=1)
        g = s[(s["design"] == design) & (s["n_dates"] <= nmax)]
        ns = [0] + sorted(g["n_dates"].unique())
        for m, _, col, ls in METHODS:
            r = g[g["method"] == m].set_index("n_dates")["r2_raw"]
            ax.plot([ns.index(k) for k in r.index], r.to_numpy(), color=col, ls=ls, lw=1.2, marker="o", ms=2.4, zorder=3)
        z = float(s0[(s0["design"] == f"{design}: n = 0") & (s0["target"] == "states")]["r2_raw"].iloc[0])
        if z >= lo:
            ax.scatter(0, z, s=22, facecolor="white", edgecolor=INK, lw=0.8, zorder=4)
        else:
            ax.annotate(f"{z:.1f}".replace("-", "−"), xy=(0, lo), xytext=(-0.42, lo + 0.07), ha="left", va="bottom", fontsize=5.5, color=INK,
                        arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.7, mutation_scale=6))  # fmt: skip
        ax.set_ylim(lo, hi)
        ax.set_xlim(-0.5, len(ns) - 0.5)
        ax.set_xticks(range(len(ns)))
        show = {0, 1, 5, 10, 20, 30, 40, 50, 60} if len(ns) > 9 else {0, 1, 5, 20, 30}
        ax.set_xticklabels([str(k) if k in show else "" for k in ns], fontsize=6)
        ax.tick_params(labelsize=6.5, length=2.5)
        ax.set_yticks([-1, -0.5, 0, 0.5])
        if j == 0:
            ax.set_yticklabels(["−1", "−0.5", "0", "0.5"])
            ax.set_ylabel("Community-state R² on the other samples", fontsize=7)
        else:
            ax.set_yticklabels([])
        ax.set_title(lab, fontsize=7, color=INK, pad=3)
        if j == 1:
            ax.set_xlabel("Local samples added", fontsize=7)
    hs = [plt.Line2D([], [], color=col, ls=ls, lw=1.2) for _, _, col, ls in METHODS]
    hs += [plt.Line2D([], [], marker="o", ls="", mfc="white", mec=INK, ms=4.5), plt.Line2D([], [], color="#D55E00", ls=":", lw=1.0)]
    labs = [t for _, t, _, _ in METHODS] + ["Bio-GO-SHIP model alone", "Bio-GO-SHIP's own skill (within cruises)"]
    fig.legend(hs, labs, loc="upper left", bbox_to_anchor=(0.03, 0.475), ncol=2, fontsize=6.3, frameon=False,
               handlelength=1.8, handletextpad=0.4, columnspacing=0.8)  # fmt: skip
    fig.text(0.005, 0.475, "c", fontsize=10, fontweight="bold")


# d: per-state R2 per dataset (Bio-GO-SHIP leave-cruise-out; external sets after n local samples, method of c)
STATE_SETS = [("Bio-GO-SHIP", "Bio-GO-\nSHIP", 0, "leave-cruise-out"), ("Tara Pacific", "Tara\nPacific", 30, "pooled x10 + offset"),
              ("EMO BON", "EMO\nBON", 20, "pooled x10 + offset"), ("Monterey Bay", "Monterey\nBay", 30, "BGS + local ridge")]  # fmt: skip
ABSENT = 0.02


def panel_d(fig):
    from matplotlib.colors import LinearSegmentedColormap

    S = pd.read_csv(FS / "state_scores.csv")
    cmap = LinearSegmentedColormap.from_list("b", ["#f4f3ef", "#9ecae1", "#2171b5", "#08306b"])
    ax = fig.add_axes([0.73, 0.085, 0.26, 0.27])
    n = len(STATES)
    for j, (ds, _, nd, m) in enumerate(STATE_SETS):
        x = S[(S["dataset"] == ds) & (S["n_dates"] == nd) & (S["method"] == m)].set_index("state")
        for i, (c, _, _) in enumerate(STATES):
            y = n - 1 - i
            v, mf = x.loc[c, "r2"], x.loc[c, "mean_fraction"]
            if mf < ABSENT:
                ax.add_patch(plt.Rectangle((j - 0.5, y - 0.5), 1, 1, facecolor="white", edgecolor="#d9d8d3", hatch="////", lw=0))
                ax.text(j, y, "absent", ha="center", va="center", fontsize=5.2, color=MUTED)
                continue
            ax.add_patch(plt.Rectangle((j - 0.5, y - 0.5), 1, 1, facecolor=cmap(np.clip(v, 0, 0.9) / 0.9), edgecolor="white", lw=1.2))
            t = f"{v:.2f}" if v > -1 else "<−1"
            ax.text(j, y, t.replace("-", "−"), ha="center", va="center", fontsize=6, color="white" if v > 0.45 else INK)
    for i, (c, name, col) in enumerate(STATES):
        y = n - 1 - i
        ax.text(-0.68, y, SHORT[c], ha="right", va="center", fontsize=6, color=INK, linespacing=0.95)
        ax.add_patch(plt.Rectangle((-0.6, y - 0.32), 0.08, 0.64, color=col, clip_on=False))
    ax.set_xlim(-0.6, len(STATE_SETS) - 0.5)
    ax.set_ylim(-0.5, n - 0.5)
    ax.set_xticks(range(len(STATE_SETS)))
    ax.set_xticklabels([f"{lab}\n" + ("cruise out" if nd == 0 else f"n = {nd}") for _, lab, nd, _ in STATE_SETS], fontsize=6.2)
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=2)
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    fig.text(0.545, 0.475, "d", fontsize=10, fontweight="bold")


def main():
    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    ds = pd.read_csv(RES / "dataset_summary.csv").set_index("dataset")
    pts = pd.read_csv(RES / "map_points.csv")
    fig = plt.figure(figsize=(7.2, 5.6))
    top = lambda y: 0.5 + 0.5 * y  # noqa: E731  (a, b laid out on the upper half; coordinates as the former 2.9-inch figure)
    a = fig.add_axes([0.14, top(0.30), 0.37, 0.5 * 0.62])
    b = fig.add_axes([0.56, top(0.18), 0.43, 0.5 * 0.76])

    # a: composition bars
    for i, (key, lab) in enumerate(DATASETS):
        y = len(DATASETS) - 1 - i
        r = ds.loc[key]
        cap = r["captured_k8"]
        left = 0.0
        for c, _, col in STATES:
            w = cap * r[f"frac_{c}"]
            a.barh(y, w, left=left, height=0.62, color=col, edgecolor="white", lw=0.6)
            left += w
        a.barh(y, 1 - cap, left=left, height=0.62, color=GREY, edgecolor="white", lw=0.6)
        a.text(1.015, y, f"{100 * (1 - cap):.0f}%", va="center", ha="left", fontsize=7, color=MUTED)
        a.text(-0.02, y, f"{lab}\n", va="center", ha="right", fontsize=7.5, color=INK)
        a.text(-0.02, y - 0.17, f"n = {int(r['rows']):,}", va="center", ha="right", fontsize=6.5, color=MUTED)
    a.text(1.015, len(DATASETS) - 0.45, "not\ncaptured", va="bottom", ha="left", fontsize=6.5, color=MUTED, linespacing=0.95)
    a.set_xlim(0, 1)
    a.set_ylim(-0.5, len(DATASETS) - 0.2)
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    a.set_xticks([0, 0.25, 0.5, 0.75, 1])
    a.set_xticklabels(["0", "25", "50", "75", "100"])
    a.set_xlabel("Share of community composition (%)", fontsize=7.5)
    a.tick_params(labelsize=7)
    handles = [plt.Rectangle((0, 0), 1, 1, color=col) for _, _, col in STATES] + [plt.Rectangle((0, 0), 1, 1, color=GREY)]
    labels = [n for _, n, _ in STATES] + ["Not captured by the 8 states"]
    fig.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.005, top(-0.005)), ncol=3, fontsize=6.5, frameon=False,
               handlelength=1.0, handleheight=0.9, columnspacing=0.9, handletextpad=0.4)  # fmt: skip
    fig.text(0.005, top(0.95), "a", fontsize=10, fontweight="bold")

    # b: map
    for ring in land_rings():
        b.fill(ring[:, 0], ring[:, 1], color=LAND_FILL, lw=0)
    g = pts[pts["dataset"] == "Bio-GO-SHIP"]
    b.scatter(g["lon"], g["lat"], s=1.5, color="#a9a8a3", lw=0, label="Bio-GO-SHIP (training)", zorder=2)
    for key, (mk, s, col) in MARK.items():
        g = pts[pts["dataset"] == key].drop_duplicates(["lat", "lon"])
        lab = dict(DATASETS)[key]
        b.scatter(g["lon"], g["lat"], s=s, marker=mk, facecolor=col, edgecolor="white", lw=0.3, alpha=0.9, label=lab, zorder=3)
    b.set_xlim(-180, 180)
    b.set_ylim(-75, 85)
    b.set_aspect("equal")
    b.set_xticks([])
    b.set_yticks([])
    for sp in b.spines.values():
        sp.set_visible(False)
    b.legend(loc="lower left", bbox_to_anchor=(0.0, -0.2), ncol=3, fontsize=6.5, frameon=False, handletextpad=0.2, columnspacing=0.8,
             markerscale=1.0)  # fmt: skip
    fig.text(0.545, top(0.95), "b", fontsize=10, fontweight="bold")
    panel_c(fig)
    panel_d(fig)
    supp_harmonization()
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig4_external_datasets.{ext}", dpi=300)
    print(f"wrote {OUT / 'fig4_external_datasets.png'}")


if __name__ == "__main__":
    main()
