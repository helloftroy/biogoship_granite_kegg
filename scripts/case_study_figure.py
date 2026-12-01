#!/usr/bin/env python3
"""R89: case-study figure. Six vignettes of what the satellite does and does not see in gene content.

  a  biosynthesis: Granite vs in-situ temperature R2 (main model) for core prokaryotic KOs; amino-acid and nucleotide
     KOs highlighted (11 of the 37 'Granite clearly better' KOs; hypergeometric p 0.008)
  b  those 11 KOs follow the oligotrophic-gyre community state: Spearman rho of each KO (adjusted CLR) with each NMF-5
     state fraction (R85), against the median over other prokaryotic KOs
  c  nutrient genes with a modelled field: held-out R2 of Granite PCs and of Granite PCs + PISCES nitrate (urease, urea
     transport) or + PISCES phosphate (pho regulon, pst) (R61/R71 added_fields.csv)
  d  pho regulon beyond composition: within-cruise rank correlation of the species-composition residual with in-situ
     phosphate (R87), against all core prokaryotic KOs
  e  Synechococcus pigments: phycoerythrin : phycocyanin gene ratio against the blue : green reflectance ratio
     log(443/560), both centred within cruise (R83)
  f  patchy nitrogen genes: within-cruise presence AUC from technical, temperature, raw satellite and Granite models
     (R65/R75 focus models)

Inputs: main_model/{ko_categories.csv, added_fields.csv}, ko_composition/nmf/{nmf_weights_hel_k5.csv,
nmf_route_ko.csv}, pho_case/all_kos.csv, pigment_band_check/pe_pc_tiles.csv, hurdle/focus_models.csv
Outputs: figures/output/case_studies.png/pdf; data/results/case_studies/numbers.txt
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/case_study_figure.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
RES = REPO / "data" / "results"
OUT = RES / "case_studies"
FIG = REPO / "figures" / "output"
STATES = [("c4_all", "Tropical\nsurface", "#D55E00"), ("c1_all", "Prochloro-\ncoccus", "#E69F00"),
          ("c3_all", "Oligotrophic\ngyre", "#CC79A7"), ("c2_all", "?", "#56B4E9"), ("c5_all", "Cold\nproductive", "#0072B2")]  # fmt: skip
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def short(name):
    return str(name).split(";")[0].split(",")[0].strip()


def state_rho(kos):
    import main_model as mm
    from water_mass_test import features

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    W = pd.read_csv(RES / "ko_composition" / "nmf" / "nmf_weights_hel_k5.csv", index_col="tile_key")
    assert (W.index == d["unit"].index).all()
    ya = pd.DataFrame(d["ya"], columns=d["kos"])[kos].rank()
    return pd.DataFrame({c: [np.corrcoef(ya[k], W[c].rank())[0, 1] for k in kos] for c, _, _ in STATES}, index=kos)


def main():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "Arial", "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42})  # fmt: skip
    cat = pd.read_csv(RES / "main_model" / "ko_categories.csv", index_col=0)
    dom = pd.read_csv(RES / "ko_composition" / "nmf" / "nmf_route_ko.csv", index_col="ko")["domain"]
    cat["domain"] = dom.reindex(cat.index)
    names = pd.read_csv(RES / "ko_domain" / "ko_domain_reads.csv", index_col="ko")["name"]
    fig = plt.figure(figsize=(7.2, 8.6))
    gs = fig.add_gridspec(3, 2, hspace=0.52, wspace=0.36, left=0.08, right=0.97, top=0.97, bottom=0.06)
    ax = [fig.add_subplot(gs[i, j]) for i in range(3) for j in range(2)]
    AA = "#7B3294"

    # a. biosynthesis: Granite vs temperature
    a = ax[0]
    pk = cat[cat["domain"] == "prokaryotic"]
    aa = pk["group"].isin(["Amino acids", "Nucleotides"])
    a.scatter(pk.loc[~aa, "temp"], pk.loc[~aa, "granite"], s=3, lw=0, color="#c8c8c8", rasterized=True, label="Other prokaryotic KOs")
    a.scatter(pk.loc[aa, "temp"], pk.loc[aa, "granite"], s=4, lw=0, color=AA, alpha=0.45, rasterized=True,
              label="Amino-acid & nucleotide biosynthesis")  # fmt: skip
    gb = pk[aa & (pk["category"] == "granite")]
    a.scatter(gb["temp"], gb["granite"], s=14, facecolor="none", edgecolor="black", lw=0.7, label="Granite clearly better")
    a.plot([-0.2, 0.8], [-0.2, 0.8], color="#777777", lw=0.6, ls=(0, (3, 2)))
    lab = {"K12251": (0.02, 0.62), "K01945": (-0.17, 0.47), "K00147": (-0.17, 0.30), "K04518": (0.42, 0.62), "K02500": (0.40, 0.38)}
    for k, (tx, ty) in lab.items():
        if k in cat.index:
            a.annotate(short(names.get(k)), (cat.loc[k, "temp"], cat.loc[k, "granite"]), xytext=(tx, ty), fontsize=6.5,
                       style="italic", arrowprops=dict(arrowstyle="-", lw=0.4, color="#555555"))  # fmt: skip
    a.set_xlim(-0.2, 0.8)
    a.set_ylim(-0.2, 0.8)
    a.set_xlabel("R², in-situ temperature")
    a.set_ylabel("R², Granite PCs")
    a.legend(frameon=False, fontsize=6, loc="lower right", markerscale=2, handletextpad=0.2)
    allgb = cat["category"] == "granite"
    aall = cat["group"].isin(["Amino acids", "Nucleotides"])
    p_h = hypergeom.sf((allgb & aall).sum() - 1, len(cat), aall.sum(), allgb.sum())
    say(f"a: prokaryotic KOs {len(pk)}, amino/nucleotide {aa.sum()}; median Granite / temp: biosynthesis "
        f"{pk.loc[aa, 'granite'].median():.3f} / {pk.loc[aa, 'temp'].median():.3f}, other {pk.loc[~aa, 'granite'].median():.3f} / "
        f"{pk.loc[~aa, 'temp'].median():.3f}; Granite clearly better {allgb.sum()} of which biosynthesis {(allgb & aall).sum()} "
        f"(base {aall.sum()} of {len(cat)}; p {p_h:.4f})")  # fmt: skip
    for k in lab:
        say(f"   {short(names.get(k))}: Granite {cat.loc[k, 'granite']:.3f}, temperature {cat.loc[k, 'temp']:.3f}")

    # b. which state they follow
    b = ax[1]
    other = pk.index[~aa].tolist()
    rho = state_rho(gb.index.tolist() + other)
    rg, ro = rho.loc[gb.index], rho.loc[other]
    for i, (c, nm, col) in enumerate(STATES):
        jit = (np.arange(len(rg)) - len(rg) / 2) * 0.025
        b.scatter(i + jit, rg[c], s=12, color=col, lw=0, zorder=3)
        b.plot([i - 0.3, i + 0.3], [ro[c].median()] * 2, color="#555555", lw=1.2, zorder=2)
        q1, q3 = ro[c].quantile([0.25, 0.75])
        b.add_patch(plt.Rectangle((i - 0.3, q1), 0.6, q3 - q1, color="#e6e6e6", lw=0, zorder=1))
    b.axhline(0, color="#999999", lw=0.5)
    b.set_xticks(range(len(STATES)), [nm for _, nm, _ in STATES], fontsize=6.3)
    b.set_ylabel("Spearman ρ with state fraction")
    b.set_ylim(-0.85, 1.15)
    b.text(0.02, 0.995, "dots: the 11 biosynthesis KOs Granite predicts best\ngrey: other prokaryotic KOs (median, IQR)",
           transform=b.transAxes, fontsize=6, va="top", color="#444444")  # fmt: skip
    say("b: rho with states, 11 KOs (median, range) vs other prokaryotic KOs (median):")
    for c, nm, _ in STATES:
        say(f"   {nm.replace(chr(10), ' '):22s} {rg[c].median():+.3f} ({rg[c].min():+.3f} to {rg[c].max():+.3f}) vs {ro[c].median():+.3f}")

    # c. nutrient genes with a modelled field
    c = ax[2]
    af = pd.read_csv(RES / "main_model" / "added_fields.csv")
    af = af[af["tiles"] == af["tiles"].max()]
    sel = [("nitrate", ["K01430", "K01429", "K01428", "K03190", "K03187", "K03188", "K03189", "K11962", "K11961"], "#1b7837"),
           ("phosphate", ["K07636", "K07657", "K02039", "K02040", "K02037", "K02038", "K02036"], "#b35806")]  # fmt: skip
    yy, ticks = 0.6, []
    for var, kos, col in sel:
        t = af[(af["variable"] == var) & af["ko"].isin(kos)].set_index("ko").reindex(kos).dropna(subset=["gain"])
        for k, r in t.iterrows():
            c.plot([r["baseline"], r["added"]], [yy, yy], color=col, lw=1.0, alpha=0.6)
            c.scatter(r["baseline"], yy, s=14, facecolor="white", edgecolor=col, lw=0.9, zorder=3)
            c.scatter(r["added"], yy, s=14, color=col, lw=0, zorder=3)
            ticks.append((yy, short(names.get(k))))
            say(f"c: {short(names.get(k)):6s} + {var}: {r['baseline']:.3f} -> {r['added']:.3f} (+{r['gain']:.3f}), cruises improved {int(r['cruises_improved'])}")
            yy += 1
        c.text(0.74, yy - len(t) - 0.2, f"+ PISCES {var}", color=col, fontsize=6.5, ha="right", va="bottom", fontweight="bold")
        yy += 1.0
    c.set_yticks([t for t, _ in ticks], [n for _, n in ticks], fontsize=6.3, style="italic")
    c.set_ylim(yy - 0.6, -0.9)
    c.set_xlim(0, 0.75)
    c.set_xlabel("R² (open: Granite PCs; filled: + modelled nutrient field)")

    # d. pho regulon beyond composition
    d_ = ax[3]
    pc = pd.read_csv(RES / "pho_case" / "all_kos.csv", index_col="ko")
    nul = pc[pc["domain"] == "prokaryotic"]["rho_species_insitu"]
    d_.hist(nul, bins=50, color="#d9d9d9", lw=0)
    groups = [("pho regulon", ["K07636", "K07657", "K02039", "K07659"], "#b35806"),
              ("pst transport", ["K02040", "K02037", "K02038", "K02036"], "#f1a340"),
              ("urease (ureAB)", ["K14048"], "#1b7837"), ("phosphonate (phnCDE)", ["K02041", "K02044", "K02042"], "#777777")]  # fmt: skip
    top = d_.get_ylim()[1]
    for gi, (gname, kos, col) in enumerate(groups):
        v = pc.loc[kos, "rho_species_insitu"]
        yv = top * (0.92 - 0.1 * gi)
        d_.scatter(v, [yv] * len(v), s=16, color=col, zorder=3, lw=0)
        d_.text(0.42, yv, gname, color=col, fontsize=6.3, va="center", ha="right")
        say(f"d: {gname}: " + ", ".join(f"{short(names.get(k))} {pc.loc[k, 'rho_species_insitu']:+.3f}" for k in kos))
    d_.axvline(0, color="#999999", lw=0.5)
    d_.set_xlim(-0.45, 0.45)
    d_.set_xlabel("ρ within cruise: residual after species composition\nvs in-situ phosphate")
    d_.set_ylabel("Prokaryotic KOs")
    say(f"d: null (prokaryotic KOs) median {nul.median():+.3f}, 5th pct {nul.quantile(0.05):+.3f}")

    # e. Synechococcus pigments
    e = ax[4]
    pt = pd.read_csv(RES / "pigment_band_check" / "pe_pc_tiles.csv")
    x = pt.groupby("cruise")["log_443_560"].rank(pct=True)
    y = pt.groupby("cruise")["pe_pc"].rank(pct=True)
    e.scatter(x, y, s=3, lw=0, color="#9e9ac8", alpha=0.6, rasterized=True)
    bins = pd.cut(x, np.linspace(0, 1, 11))
    bm = pd.DataFrame({"x": x, "y": y}).groupby(bins).agg(x=("x", "mean"), y=("y", "mean"), q1=("y", lambda v: v.quantile(0.25)),
                                                          q3=("y", lambda v: v.quantile(0.75)))  # fmt: skip
    e.fill_between(bm["x"], bm["q1"], bm["q3"], color="#54278f", alpha=0.15, lw=0)
    e.plot(bm["x"], bm["y"], color="#54278f", lw=1.4, marker="o", ms=3)
    r = np.corrcoef(x, y)[0, 1]
    per = pt.assign(x=x, y=y).groupby("cruise").apply(lambda g: g["x"].corr(g["y"]))
    e.text(0.03, 0.97, f"rank r = {r:.2f} within cruise ({len(pt):,} tiles)\npositive in {(per > 0).sum()} of {len(per)} cruises",
           transform=e.transAxes, fontsize=6.5, va="top")  # fmt: skip
    e.set_xlabel("Blue : green reflectance, log(443/560 nm)\n(rank within cruise)")
    e.set_ylabel("Phycoerythrin : phycocyanin genes\n(rank within cruise)")
    e.set_xlim(0, 1)
    e.set_ylim(0, 1)
    for f_ in ["log_490_560", "chl_index", "Oa02", "SST"]:
        rx_ = pt.groupby("cruise")[f_].rank(pct=True)
        say(f"e: rank r within cruise with {f_}: {np.corrcoef(rx_, y)[0, 1]:.3f}")
    say(f"e: tiles per cruise: " + ", ".join(f"{k} {v}" for k, v in pt.groupby("cruise").size().items()))
    say(f"e: PE:PC vs log(443/560), within-cruise rank r {r:.3f}; per cruise: " + ", ".join(f"{k} {v:+.2f}" for k, v in per.items()))

    # f. patchy nitrogen genes
    f = ax[5]
    fm = pd.read_csv(RES / "hurdle" / "focus_models.csv")
    genes = [("K02588", "nifH"), ("K02586", "nifD"), ("K10945", "amoB"), ("K10946", "amoC"), ("K00372", "nasA")]
    mods = [("technical", "Depth + platform", "#bdbdbd", "s"), ("temperature", "Temperature", "#c0457e", "^"),
            ("raw_satellite", "Raw satellite", "#eb6834", "v"), ("granite", "Granite PCs", "#0072B2", "o")]  # fmt: skip
    for i, (k, g) in enumerate(genes):
        for j, (m, ml, col, mk) in enumerate(mods):
            v = fm[(fm["ko"] == k) & (fm["model"] == m)]["auc_within"]
            if len(v):
                f.scatter(i + (j - 1.5) * 0.15, v.iloc[0], s=18, marker=mk, color=col, lw=0, label=ml if i == 0 else None, zorder=3)
        say(f"f: {g}: " + ", ".join(f"{m} {fm[(fm['ko'] == k) & (fm['model'] == m)]['auc_within'].iloc[0]:.3f}" for m, *_ in mods
                                       if len(fm[(fm['ko'] == k) & (fm['model'] == m)])))  # fmt: skip
    f.axhline(0.5, color="#999999", lw=0.5, ls=(0, (3, 2)))
    f.set_xticks(range(len(genes)), [g for _, g in genes], style="italic")
    f.set_ylim(0.4, 0.85)
    f.set_ylabel("Presence, within-cruise AUC")
    f.legend(frameon=False, fontsize=6, loc="upper left", ncol=2, handletextpad=0.1, columnspacing=0.6)
    for i, axx in enumerate(ax):
        axx.text(-0.2 if i % 2 == 0 else -0.17, 1.03, "abcdef"[i], transform=axx.transAxes, fontsize=10, fontweight="bold", va="bottom")
    for suf in ("png", "pdf"):
        fig.savefig(FIG / f"case_studies.{suf}", dpi=300)
    (OUT / "numbers.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
