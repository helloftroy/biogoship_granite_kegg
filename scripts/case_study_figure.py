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
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 1, hspace=0.42, left=0.08, right=0.97, top=0.96, bottom=0.08, height_ratios=[1, 1.15])
    g0 = gs[0].subgridspec(1, 3, wspace=0.42)
    g1 = gs[1].subgridspec(1, 2, wspace=0.36)
    ax = {"a": fig.add_subplot(g0[0]), "b": fig.add_subplot(g0[1]), "c": fig.add_subplot(g0[2]),
          "d": fig.add_subplot(g1[0]), "e": fig.add_subplot(g1[1])}  # fmt: skip
    AA = "#7B3294"

    # a, b. biosynthesis score against the gyre state and against temperature
    pk = cat[cat["domain"] == "prokaryotic"]
    aa = pk["group"].isin(["Amino acids", "Nucleotides"])
    gb = pk[aa & (pk["category"] == "granite")]
    allgb = cat["category"] == "granite"
    aall = cat["group"].isin(["Amino acids", "Nucleotides"])
    p_h = hypergeom.sf((allgb & aall).sum() - 1, len(cat), aall.sum(), allgb.sum())
    say(f"biosynthesis: Granite clearly better {allgb.sum()} of which amino-acid/nucleotide {(allgb & aall).sum()} "
        f"(base {aall.sum()} of {len(cat)}; p {p_h:.4f}); the {len(gb)} KOs: " + ", ".join(short(names.get(k)) for k in gb.index))  # fmt: skip
    import main_model as mm
    from water_mass_test import features

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    dd = mm.setup("clr_all", features(), ks)
    W = pd.read_csv(RES / "ko_composition" / "nmf" / "nmf_weights_hel_k5.csv", index_col="tile_key")
    assert (W.index == dd["unit"].index).all()
    Y = pd.DataFrame(dd["ya"], columns=dd["kos"])[gb.index]
    score = ((Y - Y.mean()) / Y.std()).mean(1).to_numpy()
    gyre = W["c3_all"].to_numpy()
    temp = dd["unit"]["temperature_c"].to_numpy(float)
    cr = dd["cr"]
    pd.DataFrame({"tile_key": W.index, "cruise": cr, "biosynthesis_score": score, "gyre_fraction": gyre, "temperature": temp}).round(5).to_csv(
        OUT / "biosynthesis_score.csv", index=False)  # fmt: skip

    def rankr(x, y):
        ok = np.isfinite(x) & np.isfinite(y)
        return pd.Series(x[ok]).corr(pd.Series(y[ok]), method="spearman"), ok.sum()

    def within(x, y):
        ok = np.isfinite(x) & np.isfinite(y)
        t = pd.DataFrame({"x": x[ok], "y": y[ok], "c": cr[ok]})
        rx, ry = t.groupby("c")["x"].rank(pct=True), t.groupby("c")["y"].rank(pct=True)
        return np.corrcoef(rx, ry)[0, 1]

    for axx, x, xl, col in ((ax["a"], gyre, "Oligotrophic-gyre state fraction", "#CC79A7"),
                            (ax["b"], temp, "In-situ temperature (°C)", "#c0457e")):  # fmt: skip
        ok = np.isfinite(x)
        axx.scatter(x[ok], score[ok], s=2.5, lw=0, color=col, alpha=0.35, rasterized=True)
        q = pd.qcut(pd.Series(x[ok]), 10, duplicates="drop")
        bm = pd.DataFrame({"x": x[ok], "y": score[ok]}).groupby(q.to_numpy()).mean()
        axx.plot(bm["x"], bm["y"], color="black", lw=1.2, marker="o", ms=2.5)
        r, n = rankr(x, score)
        rw = within(x, score)
        axx.text(0.03, 0.97, f"ρ = {r:.2f}\nwithin cruise {rw:.2f}", transform=axx.transAxes, fontsize=6.5, va="top")
        axx.set_xlabel(xl)
        say(f"score vs {xl}: Spearman {r:.3f} (n {n}), within-cruise rank r {rw:.3f}")
    ax["a"].set_ylabel("Biosynthesis gene score\n(mean z, 11 KOs)")
    ax["b"].set_yticklabels([])
    ax["b"].set_ylim(ax["a"].get_ylim())
    gt = pd.Series(gyre).corr(pd.Series(temp), method="spearman")
    say(f"gyre fraction vs temperature: Spearman {gt:.3f}")

    # c. nutrient genes with a modelled field
    c = ax["d"]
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
    d_ = ax["e"]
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
    e = ax["c"]
    pt = pd.read_csv(RES / "pigment_band_check" / "pe_pc_tiles.csv")
    x = pt.groupby("cruise")["log_443_560"].rank(pct=True)
    y = pt.groupby("cruise")["pe_pc"].rank(pct=True)
    bins = pd.cut(x, np.linspace(0, 1, 11))
    bm = pd.DataFrame({"x": x, "y": y}).groupby(bins).agg(x=("x", "mean"), y=("y", "mean"), q1=("y", lambda v: v.quantile(0.25)),
                                                          q3=("y", lambda v: v.quantile(0.75)))  # fmt: skip
    e.fill_between(bm["x"], bm["q1"], bm["q3"], color="#54278f", alpha=0.15, lw=0)
    e.plot(bm["x"], bm["y"], color="#54278f", lw=1.4, marker="o", ms=3)
    r = np.corrcoef(x, y)[0, 1]
    per = pt.assign(x=x, y=y).groupby("cruise").apply(lambda g: g["x"].corr(g["y"]))
    e.text(0.03, 0.97, f"r = {r:.2f} (ranks within cruise)\n{len(pt):,} tiles; positive in\n{(per > 0).sum()} of {len(per)} cruises",
           transform=e.transAxes, fontsize=6.5, va="top")  # fmt: skip
    e.set_xlabel("Blue : green reflectance\n(443/560 nm; rank within cruise)")
    e.set_ylabel("Phycoerythrin : phycocyanin genes\n(rank within cruise; decile mean, IQR)")
    e.set_xlim(0, 1)
    e.set_ylim(0.1, 0.9)
    for f_ in ["log_490_560", "chl_index", "Oa02", "SST"]:
        rx_ = pt.groupby("cruise")[f_].rank(pct=True)
        say(f"e: rank r within cruise with {f_}: {np.corrcoef(rx_, y)[0, 1]:.3f}")
    say(f"e: tiles per cruise: " + ", ".join(f"{k} {v}" for k, v in pt.groupby("cruise").size().items()))
    say(f"e: PE:PC vs log(443/560), within-cruise rank r {r:.3f}; per cruise: " + ", ".join(f"{k} {v:+.2f}" for k, v in per.items()))

    for k, axx in ax.items():
        axx.text(-0.3 if k in "abc" else -0.2, 1.04, k, transform=axx.transAxes, fontsize=10, fontweight="bold", va="bottom")
    for suf in ("png", "pdf"):
        fig.savefig(FIG / f"fig3_case_studies.{suf}", dpi=300)
    (OUT / "numbers.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
