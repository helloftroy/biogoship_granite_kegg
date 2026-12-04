#!/usr/bin/env python3
"""R89: case-study figure. Six vignettes of what the satellite does and does not see in gene content.

  a  biosynthesis: Granite vs in-situ temperature R2 (main model) for core prokaryotic KOs; amino-acid and nucleotide
     KOs highlighted (11 of the 37 'Granite clearly better' KOs; hypergeometric p 0.008)
  b  those 11 KOs follow the oligotrophic-gyre community state: Spearman rho of each KO (adjusted CLR) with each NMF-5
     state fraction (R85), against the median over other prokaryotic KOs
  c  nutrient genes with a modelled field: held-out R2 of Granite PCs and of Granite PCs + PISCES nitrate (urease, urea
     transport) or + PISCES phosphate (pho regulon, pst) (R61/R71 added_fields.csv)
  d  pho regulon beyond composition (Figure 3c): gene abundance relative to the species-composition expectation
     (species residual, log2, cruise mean removed) by fifth of in-situ phosphate ranked within cruise (R87; R89 addendum)
  e  Synechococcus pigments: phycoerythrin : phycocyanin gene ratio against the blue : green reflectance ratio
     log(443/560), both centred within cruise (R83)
  f  patchy nitrogen genes: within-cruise presence AUC from technical, temperature, raw satellite and Granite models
     (R65/R75 focus models)

Inputs: main_model/{ko_categories.csv, added_fields.csv}, ko_composition/nmf/{nmf_weights_hel_k5.csv,
nmf_route_ko.csv}, pho_case/focal_residuals.csv, pigment_band_check/pe_pc_tiles.csv, hurdle/focus_models.csv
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
sys.path.insert(0, str(Path(__file__).resolve().parent))
from state_names import WRAP_K5  # noqa: E402

STATES = [(c, WRAP_K5[c], col) for c, col in (("c4_all", "#D55E00"), ("c1_all", "#E69F00"), ("c3_all", "#CC79A7"),
                                               ("c2_all", "#56B4E9"), ("c5_all", "#0072B2"))]  # fmt: skip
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
    # Paper Figure 3 (R101): three panels, a pigments, b nutrient fields, c pho regulon. The biosynthesis comparison
    # (old panels a, b) is still computed and logged to numbers.txt but no longer drawn.
    fig = plt.figure(figsize=(7.2, 3.3))
    gs = fig.add_gridspec(1, 3, wspace=0.62, left=0.085, right=0.98, top=0.92, bottom=0.2, width_ratios=[1, 0.95, 1])
    ax = {"a": fig.add_subplot(gs[0]), "b": fig.add_subplot(gs[1]), "c": fig.add_subplot(gs[2])}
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

    for x, xl in ((gyre, "Oligotrophic-gyre state fraction"), (temp, "In-situ temperature (°C)")):
        r, n = rankr(x, score)
        rw = within(x, score)
        say(f"score vs {xl}: Spearman {r:.3f} (n {n}), within-cruise rank r {rw:.3f}")
    gt = pd.Series(gyre).corr(pd.Series(temp), method="spearman")
    say(f"gyre fraction vs temperature: Spearman {gt:.3f}")

    # c. nutrient genes with a modelled field
    c = ax["b"]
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
    c.set_xlabel("Held-out R²\n(open: Granite PCs; filled: + nutrient field)")

    # d. pho regulon beyond composition, shown directly: gene residual after species composition (log2, centred within
    # cruise) by fifth of in-situ phosphate within cruise (cruises with >= 10 tiles); mean +/- SE over tiles
    d_ = ax["c"]
    fr = pd.read_csv(RES / "pho_case" / "focal_residuals.csv", index_col=0)
    fr = fr[fr["phosphate_insitu"].notna()]
    fr = fr[fr.groupby("cruise")["cruise"].transform("size") >= 10]
    xb = pd.cut(fr.groupby("cruise")["phosphate_insitu"].rank(pct=True), np.linspace(0, 1, 6), labels=False)
    groups = [("Pho regulon", ["K07636", "K07657", "K02039", "K07659"], "#b35806", "-"),
              ("pst transport", ["K02040", "K02037", "K02038", "K02036"], "#f1a340", "-"),
              ("urease (ureAB)", ["K14048"], "#1b7837", "-"),
              ("phnCDE", ["K02041", "K02044", "K02042"], "#8a8984", "--")]  # fmt: skip
    d_.axhline(0, color="#222222", lw=0.8, ls=":", zorder=1)
    xs = np.arange(5)
    for gname, kos, col, ls in groups:
        v = fr[kos].mean(1) / np.log(2)
        v = v - v.groupby(fr["cruise"]).transform("mean")
        m, se = v.groupby(xb).mean(), v.groupby(xb).sem()
        d_.errorbar(xs, m, yerr=se, color=col, ls=ls, lw=1.4, marker="o", ms=3.5, capsize=0, elinewidth=0.8, label=gname, zorder=3)
        say(f"d: {gname}: log2 residual by phosphate fifth " + ", ".join(f"{a:+.3f}" for a in m) + "; SE " + ", ".join(f"{a:.3f}" for a in se)
            + "; % " + ", ".join(f"{(2 ** a - 1) * 100:+.0f}" for a in m))  # fmt: skip
    say(f"d: {len(fr)} tiles, {fr['cruise'].nunique()} cruises; median phosphate by fifth (umol/kg) "
        + ", ".join(f"{a:.3f}" for a in fr["phosphate_insitu"].groupby(xb).median()))  # fmt: skip
    pct = [30, 20, 10, 0, -10, -20, -30]
    d_.set_yticks([np.log2(1 + q / 100) for q in pct], [f"+{q}%" if q > 0 else ("0" if q == 0 else f"\u2212{-q}%") for q in pct])
    d_.set_ylim(np.log2(0.68), np.log2(1.33))
    pmed = fr["phosphate_insitu"].groupby(xb).median()
    d_.set_xticks(xs, [f"{v:.2f}" for v in pmed])
    say("d: phosphate IQR by fifth (umol/kg) " + ", ".join(f"{a:.3f}-{b:.3f}" for a, b in zip(fr["phosphate_insitu"].groupby(xb).quantile(0.25),
                                                                                     fr["phosphate_insitu"].groupby(xb).quantile(0.75))))  # fmt: skip
    d_.set_xlim(-0.3, 4.3)
    d_.set_xlabel("In-situ phosphate (µmol/kg)\nmedian of each fifth within cruise")
    d_.set_ylabel("Gene abundance vs expected\nfrom the species present")
    d_.text(4.25, 0.012, "as expected", fontsize=6.3, color="#222222", ha="right", va="bottom")
    d_.legend(loc="upper right", fontsize=6.3, frameon=False, handlelength=1.8, handletextpad=0.4, borderaxespad=0.2)

    # e. Synechococcus pigments
    e = ax["a"]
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
        axx.text({"a": -0.36, "b": -0.42, "c": -0.3}[k], 1.03, k, transform=axx.transAxes, fontsize=10, fontweight="bold", va="bottom")
    for suf in ("png", "pdf"):
        fig.savefig(FIG / f"fig3_case_studies.{suf}", dpi=300)
    (OUT / "numbers.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
