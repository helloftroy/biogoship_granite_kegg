#!/usr/bin/env python3
"""R78: each KO against its main carrier taxon ("rides along" vs "adaptation").

Per-taxon KO counts: the cov50 level-2 (phylum/division) files of R50, data/targets/taxa/ko_by_taxon/<lib>/
level_2_phylum_division_ko_counts.tsv.gz, summed over the libraries of a sample with the library -> sample mapping and
filters of the KO targets (as scripts/sequencing_effort.py). GTDB and NCBI names of the same phylum are merged (SYN);
"Bacteria;Bacteria", "Eukaryota;Eukaryota", "...;unclassified ..." are unassigned and never a carrier.

Per KO of the main model (the 3,933 KOs of ko_clr.csv):
  main carrier  the phylum with most of the KO's reads, pooled over samples; dominance = that share
Targets per sample, CLR-like with half-count pseudocounts as build_ko_targets.py:
  carrier       log(phylum reads + 0.5) minus the sample's mean over the phyla in >= 90% of samples (phylum CLR from
                KO reads; one column per carrier phylum)
  within        log(KO reads in its main carrier + 0.5) - log(carrier reads + 0.5): the KO's share inside its carrier
Fitted as the main model (scripts/main_model.py setup + loco: technical part removed in-sample, platform + read-pair
spline; Granite 32 PCs; ridge penalty per column by leave-cruise-out; 13 cruises held out). KO R2 is the main model's
(data/results/main_model/ko_temperature.csv, embedding / ridge).

Parts: build (sample tables), fit, figure
Outputs: data/results/ko_carrier/{carrier_samples.csv, within_samples.csv, ko_carrier.csv, carrier_r2.csv,
summary.txt}; figures/output/ko_carrier.png/pdf
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/ko_carrier.py --parts build fit figure [--level 6]
--level n (R79): carriers at level n (6 = genus; data/results/ko_carrier/level<n>/, figures/output/ko_carrier_<rank>.png).
KO totals and the KO-CLR base always come from the level-2 file, so KO CLR = carrier + within + rest stays exact; the
carrier and within terms use the level-n file.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
OUT = REPO / "data" / "results" / "ko_carrier"  # level 2; other levels in OUT / f"level{n}"
LEVEL = 2
LEVELFILE = {2: "level_2_phylum_division", 3: "level_3_class", 4: "level_4_order", 5: "level_5_family", 6: "level_6_genus",
             7: "level_7_species"}  # fmt: skip
STASH = REPO / "data" / "targets" / "taxa" / "ko_by_taxon"
FIG = REPO / "figures" / "output"
SYN = {"Proteobacteria": "Pseudomonadota", "Cyanobacteria": "Cyanobacteriota", "Bacteroidetes/Chlorobi group": "Bacteroidota",
       "Actinobacteria": "Actinomycetota", "Planctomycetes": "Planctomycetota", "Chlamydiae/Verrucomicrobia group": "Verrucomicrobiota",
       "Firmicutes": "Bacillota", "Thaumarchaeota": "Thermoproteota", "Chloroflexi": "Chloroflexota", "Spirochaetes": "Spirochaetota",
       "Fibrobacteres": "Fibrobacterota", "Acidobacteria": "Acidobacteriota", "Deferribacteres": "Deferribacterota",
       "Deinococcus-Thermus": "Deinococcota", "Gemmatimonadetes": "Gemmatimonadota", "Nitrospinae": "Nitrospinota",
       "Nitrospirae": "Nitrospirota", "Lentisphaerae": "Verrucomicrobiota", "Chlorobi": "Bacteroidota",
       "Bacteroidetes": "Bacteroidota", "Verrucomicrobia": "Verrucomicrobiota", "Fusobacteria": "Fusobacteriota",
       "Tenericutes": "Bacillota", "Aquificae": "Aquificota", "Thermotogae": "Thermotogota", "Chlamydiae": "Chlamydiota",
       "Kiritimatiellaeota": "Verrucomicrobiota", "Calditrichaeota": "Calditrichota", "Candidatus Marinimicrobia": "Marinisomatota"}  # fmt: skip
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def phylum(t: pd.Series) -> pd.Series:
    dom = t.str.split(";").str[0]
    ph = t.str.split(";").str[1].fillna("")
    ph = ph.map(lambda x: SYN.get(x, x))
    un = (ph == dom) | ph.str.lower().str.startswith("unclassified") | (ph == "")
    return (dom + ";" + ph).where(~un, "unassigned")


def taxkey(t: pd.Series, level: int) -> pd.Series:
    """Carrier key at a level. Level 2: domain;phylum with GTDB/NCBI synonyms merged. Deeper: domain;<name at that
    level> (paths of the same name merged across GTDB/NCBI/PR2); placeholders (_X, _XX, Uncultured, Environmental,
    unclassified, empty) are unassigned."""
    if level == 2:
        return phylum(t)
    dom = t.str.split(";").str[0]
    name = t.str.split(";").str[level - 1].fillna("").str.strip()
    low = name.str.lower()
    un = (name == "") | name.str.contains(r"_X+$") | low.str.startswith(("uncultured", "unclassified", "environmental", "misc."))
    return (dom + ";" + name).where(~un, "unassigned")


def libraries():
    from biogoship.tables import MANIFEST_DIR, REPO_ROOT
    from build_ko_targets import CONTROL, library_samples

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv", index_col="sample_key")
    tot = pd.read_csv(REPO / "ko_counts_cov50_all.tsv", sep="\t", index_col=0).sum(axis=1).rename("total")
    ns = argparse.Namespace(workbook=REPO_ROOT / "FAIRe-NOAA_uci-ess-biogoship.xlsx",
                            faire_samples=REPO / "data" / "faire" / "faire_samples.csv", manifest_dir=MANIFEST_DIR)  # fmt: skip
    info = library_samples(tot.index, ns).join(tot)
    keep = (info["samp_name"].notna() & ~info["samp_name"].fillna("").str.contains(CONTROL) & info["cruise"].notna()
            & info["sample_key"].isin(ks.index) & (info["total"] >= 1e5) & ~(info["depth_m"] > 10))  # fmt: skip
    return info[keep]


def build():
    info = libraries()
    kos = pd.read_csv(REPO / "data" / "targets" / "ko_clr.csv", nrows=0).columns.drop("sample_key")
    kset = set(kos)
    ph_tot, ko_ph, ko_t2 = {}, {}, {}  # sample -> Series(taxon), Series((ko, taxon)), Series(ko) KO totals at level 2
    missing = 0
    for i, (lib, r) in enumerate(info.iterrows()):
        f2 = STASH / lib / "level_2_phylum_division_ko_counts.tsv.gz"
        f = STASH / lib / f"{LEVELFILE[LEVEL]}_ko_counts.tsv.gz"
        if not (f.exists() and f2.exists()):
            missing += 1
            continue
        t = pd.read_csv(f, sep="\t", usecols=["taxon", "ko", "count"])
        t["ko"] = t["ko"].str.replace("ko:", "", regex=False)
        t["ph"] = taxkey(t["taxon"], LEVEL)
        s = r["sample_key"]
        t2 = t if LEVEL == 2 else pd.read_csv(f2, sep="\t", usecols=["ko", "count"]).assign(ko=lambda x: x["ko"].str.replace("ko:", "", regex=False))
        c2 = t2[t2["ko"].isin(kset)].groupby("ko")["count"].sum()
        ko_t2[s] = ko_t2[s].add(c2, fill_value=0) if s in ko_t2 else c2
        a = t.groupby("ph")["count"].sum()
        ph_tot[s] = ph_tot[s].add(a, fill_value=0) if s in ph_tot else a
        b = t[t["ko"].isin(kset)].groupby(["ko", "ph"])["count"].sum()
        ko_ph[s] = ko_ph[s].add(b, fill_value=0) if s in ko_ph else b
        if i % 200 == 0:
            print(f"  {i:,} / {len(info):,} libraries", flush=True)
    say(f"level {LEVEL}: libraries {len(info):,} ({missing} without the level file); samples {len(ph_tot):,}")
    P = pd.DataFrame(ph_tot).T.fillna(0)
    pooled = pd.concat(ko_ph.values()).groupby(level=[0, 1]).sum()
    assigned = pooled.drop("unassigned", level=1, errors="ignore")
    main = assigned.groupby(level=0).idxmax().map(lambda x: x[1])
    ko_tot = pd.concat(ko_t2.values()).groupby(level=0).sum()  # all KO reads (level 2), so dominance is a share of the KO
    car = pd.DataFrame({"carrier": main, "dominance": assigned.groupby(level=0).max() / ko_tot,
                        "unassigned_share": 1 - assigned.groupby(level=0).sum() / ko_tot}).reindex(kos)  # fmt: skip
    say(f"KOs {len(kos):,}; with a carrier {car['carrier'].notna().sum():,}; carriers {car['carrier'].nunique()}")
    say(car["carrier"].value_counts().head(15).to_string())
    say(f"share of KO reads at this level (vs level 2): median {(pooled.groupby(level=0).sum() / ko_tot).median():.3f}; "
        f"unassigned at this level: median {car['unassigned_share'].median():.3f}")  # fmt: skip
    say(f"dominance median {car['dominance'].median():.3f}; >= 0.5 for {(car['dominance'] >= 0.5).sum():,}")
    # carrier CLR over phyla present in >= 90% of samples (carriers always kept)
    prev = (P > 0).mean()
    cols = sorted(set(prev[prev >= 0.9].index.drop("unassigned", errors="ignore")) | set(car["carrier"].dropna()))
    L = np.log(P[cols] + 0.5)
    base = L[[c for c in cols if prev[c] >= 0.9]].mean(axis=1)
    clr = L.sub(base, axis=0)
    say(f"taxa in the CLR base (>= 90% of samples): {(prev[cols] >= 0.9).sum()}; carrier columns {car['carrier'].nunique()}")
    within, rest, kbase = {}, {}, {}
    cvec = car["carrier"].reindex(kos)
    for s, b in ko_ph.items():
        b = b.reset_index()
        b.columns = ["ko", "ph", "count"]
        tot_k = ko_t2[s].reindex(kos).fillna(0).to_numpy()
        in_c = b[b["ph"] == b["ko"].map(cvec)].set_index("ko")["count"].reindex(kos).fillna(0).to_numpy()
        lp = np.log(P.loc[s, cvec.to_numpy()].to_numpy() + 0.5)
        within[s] = np.log(in_c + 0.5) - lp
        rest[s] = np.log(tot_k + 0.5) - np.log(in_c + 0.5)
        kbase[s] = np.log(tot_k + 0.5).mean()
    W = pd.DataFrame(within, index=kos).T
    R = pd.DataFrame(rest, index=kos).T
    kb = pd.Series(kbase)
    # carrier on the KO-CLR base, so that KO CLR = carrier_ko + within + rest exactly
    cko = np.log(P[sorted(cvec.unique())] + 0.5).sub(kb.reindex(P.index), axis=0)
    chk = (cko[cvec.to_numpy()].to_numpy() + W.reindex(cko.index).to_numpy() + R.reindex(cko.index).to_numpy())
    ref = pd.read_csv(REPO / "data" / "targets" / "ko_clr.csv", index_col="sample_key").reindex(cko.index)[kos].to_numpy()
    say(f"check: carrier + within + rest vs ko_clr.csv, max |diff| {np.nanmax(np.abs(chk - ref)):.2e} "
        f"(samples in ko_clr {np.isfinite(ref[:, 0]).sum():,})")  # fmt: skip
    cko.round(5).rename_axis("sample_key").to_csv(OUT.mkdir(parents=True, exist_ok=True) or OUT / "carrierko_samples.csv")
    R.round(5).rename_axis("sample_key").to_csv(OUT / "rest_samples.csv")
    OUT.mkdir(parents=True, exist_ok=True)
    clr[sorted(car["carrier"].dropna().unique())].round(5).rename_axis("sample_key").to_csv(OUT / "carrier_samples.csv")
    W.round(5).rename_axis("sample_key").to_csv(OUT / "within_samples.csv")
    P[cols].round(2).rename_axis("sample_key").to_csv(OUT / "taxon_reads.csv")
    car.round(5).rename_axis("ko").to_csv(OUT / "ko_carrier_assign.csv")


def fit():
    import main_model as mm
    from water_mass_test import features

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    res = {}
    for name in ("carrier", "carrierko", "within", "rest"):
        mm.TARGETS[name] = OUT / f"{name}_samples.csv"
        d = mm.setup(name, fs, ks)
        pred, _ = mm.loco(d, d["ya"], [("granite", "cv"), ("temp", "cv")])
        y = d["ya"]
        ss = ((y - y.mean(0)) ** 2).sum(0)
        res[name] = pd.DataFrame({f"r2_{m}": 1 - ((y - v) ** 2).sum(0) / ss for (m, _), v in pred.items()}, index=d["kos"])
        res[name]["tiles"] = len(y)
        say(f"{name}: {y.shape[1]} columns, {len(y)} tiles; Granite R2 median {res[name]['r2_granite'].median():.3f}")
    res["carrier"].join(res["carrierko"], rsuffix="_kobase").round(4).rename_axis("carrier").to_csv(OUT / "carrier_r2.csv")
    car = pd.read_csv(OUT / "ko_carrier_assign.csv", index_col="ko")
    ko = pd.read_csv(mm.OUT / "ko_temperature.csv").query("feature_set == 'embedding' and learner == 'ridge'").set_index("ko")
    kt = pd.read_csv(mm.OUT / "ko_temperature.csv").query("feature_set == 'temp' and learner == 'spline'").set_index("ko")
    cls = pd.read_csv(REPO / "data" / "targets" / "domain_split" / "ko_classes.csv", index_col=0)
    t = car.join(ko["r2_pooled"].rename("r2_ko")).join(kt["r2_pooled"].rename("r2_ko_temp"))
    t["r2_carrier_phylumclr"] = t["carrier"].map(res["carrier"]["r2_granite"])
    t["r2_carrier"] = t["carrier"].map(res["carrierko"]["r2_granite"])
    t["r2_carrier_temp"] = t["carrier"].map(res["carrierko"]["r2_temp"])
    t = t.join(res["rest"][["r2_granite"]].rename(columns={"r2_granite": "r2_rest"}))
    t = t.join(res["within"][["r2_granite", "r2_temp"]].rename(columns={"r2_granite": "r2_within", "r2_temp": "r2_within_temp"}))
    t = t.join(cls, rsuffix="_cls")
    t["gap"] = t["r2_ko"] - t["r2_carrier"]
    t.round(4).to_csv(OUT / "ko_carrier.csv")
    summary(t.round(4), res["carrier"], car)


def summary(t, cr, car):
    say("\ncarrier phyla (Granite / temperature R2 of the phylum CLR, KOs carried):")
    n = t["carrier"].value_counts()
    say(cr.join(n.rename("kos")).sort_values("kos", ascending=False).round(3).to_string())
    t = t.dropna(subset=["r2_ko", "r2_carrier"])
    say(f"\nKOs {len(t):,}; r(R2 KO, R2 carrier) {t[['r2_ko', 'r2_carrier']].corr().iloc[0, 1]:.3f}; "
        f"Spearman {t[['r2_ko', 'r2_carrier']].corr('spearman').iloc[0, 1]:.3f}")  # fmt: skip
    say(f"gap = R2 KO - R2 carrier: median {t['gap'].median():.3f}; above (> +0.1) {(t['gap'] > 0.1).sum():,}; "
        f"near (|gap| <= 0.1) {(t['gap'].abs() <= 0.1).sum():,}; below (< -0.1) {(t['gap'] < -0.1).sum():,}")  # fmt: skip
    say(f"r(gap, R2 within carrier) {t[['gap', 'r2_within']].corr().iloc[0, 1]:.3f}; R2 within median {t['r2_within'].median():.3f}")
    for lab, g in [("above", t[t["gap"] > 0.1]), ("near", t[t["gap"].abs() <= 0.1]), ("below", t[t["gap"] < -0.1])]:
        say(f"  {lab:5s} n {len(g):5,}: median R2 KO {g['r2_ko'].median():.3f}, carrier {g['r2_carrier'].median():.3f}, "
            f"within {g['r2_within'].median():.3f}, dominance {g['dominance'].median():.3f}")  # fmt: skip
    say("\nby carrier (KOs >= 30): median R2 KO, carrier, within, gap")
    g = t.groupby("carrier").agg(kos=("r2_ko", "size"), ko=("r2_ko", "median"), carrier=("r2_carrier", "first"),
                                 within=("r2_within", "median"), gap=("gap", "median"), dominance=("dominance", "median"))  # fmt: skip
    say(g[g["kos"] >= 30].sort_values("kos", ascending=False).round(3).to_string())
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


def figure():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    t = pd.read_csv(OUT / "ko_carrier.csv", index_col="ko").dropna(subset=["r2_ko", "r2_carrier"])
    COL = {"Bacteria": "#33a02c", "Archaea": "#eb6834", "Eukaryota": "#6a3d9a", "Viruses": "#7f7f7f"}
    dom = t["carrier"].str.split(";").str[0]
    short = lambda c: c.split(";")[-1].replace("_X", "")  # noqa: E731
    rng = np.random.default_rng(0)
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1, 1.05, 1]})
    a = ax[0]
    lo, hi = -0.45, 0.95
    xs = np.linspace(lo, hi, 2)
    a.fill_between(xs, xs - 0.1, xs + 0.1, color="#e6e6e6", lw=0, zorder=0)
    a.plot(xs, xs, color="#555555", lw=0.8, zorder=1)
    x = t["r2_carrier"] + rng.uniform(-0.012, 0.012, len(t))
    a.scatter(x, t["r2_ko"], s=3, c=dom.map(COL), alpha=0.35, lw=0, zorder=2, rasterized=True)
    n = t["carrier"].value_counts()
    big = n[n >= 30].index[:14]
    xc = t.groupby("carrier")["r2_carrier"].first()
    for c in big:
        g = t[t["carrier"] == c]["r2_ko"]
        a.plot([xc[c]] * 2, g.quantile([0.25, 0.75]), color="black", lw=1.6, zorder=3)
        a.plot(xc[c], g.median(), "o", ms=3.5, mfc="white", mec="black", mew=0.9, zorder=4)
    a.set_xlim(lo, hi)
    a.set_ylim(lo, hi)
    a.set_xlabel(f"Main carrier {'phylum' if LEVEL == 2 else LEVELFILE[LEVEL].split('_')[2]}, held-out R²")
    a.set_ylabel("KO, held-out R²")
    above, near, below = (t["gap"] > 0.1).sum(), (t["gap"].abs() <= 0.1).sum(), (t["gap"] < -0.1).sum()
    a.text(lo + 0.03, hi - 0.03, f"above: {above:,}", fontsize=6.5, va="top", color="#333333")
    a.text(hi - 0.03, lo + 0.03, f"below: {below:,}\nwithin ±0.1: {near:,}", fontsize=6.5, ha="right", va="bottom", color="#333333")
    # b: KO R2 by carrier with the carrier's own R2
    b = ax[1]
    order = list(big)
    data = [t[t["carrier"] == c]["r2_ko"].to_numpy() for c in order]
    pos = np.arange(len(order))[::-1]
    bp = b.boxplot(data, positions=pos, vert=False, widths=0.6, showfliers=False, patch_artist=True,
                   medianprops={"color": "black", "lw": 1}, whiskerprops={"lw": 0.7}, capprops={"lw": 0.7})  # fmt: skip
    for patch, c in zip(bp["boxes"], order):
        patch.set_facecolor(COL[c.split(";")[0]])
        patch.set_alpha(0.45)
        patch.set_linewidth(0.6)
    b.scatter([xc[c] for c in order], pos, marker="D", s=22, color="black", zorder=5, label="carrier taxon")
    b.set_yticks(pos, [f"{short(c)} ({n[c]})" for c in order], fontsize=7)
    b.axvline(0, color="#999999", lw=0.6)
    b.set_xlabel("Held-out R²")
    b.legend(frameon=False, fontsize=6.5, loc="lower left", bbox_to_anchor=(0.0, 1.0), handletextpad=0.2, borderaxespad=0)
    # c: gap vs R2 of the share within the carrier
    c_ = ax[2]
    c_.axhline(0, color="#999999", lw=0.6)
    c_.axvline(0, color="#999999", lw=0.6)
    c_.scatter(t["r2_within"], t["gap"], s=3, c=dom.map(COL), alpha=0.35, lw=0, rasterized=True)
    bins = pd.cut(t["r2_within"], [-1, 0, 0.1, 0.2, 0.3, 0.5, 1])
    m = t.groupby(bins, observed=True).agg(x=("r2_within", "median"), y=("gap", "median"), n=("gap", "size"))
    m = m[m["n"] >= 20]
    c_.plot(m["x"], m["y"], "-o", color="black", ms=3, lw=1.2)
    c_.set_xlim(-0.4, 0.8)
    c_.set_ylim(-0.9, 0.6)
    c_.set_xlabel("KO share within carrier, R²")
    c_.set_ylabel("KO R² − carrier R²")
    for k, v in COL.items():
        if k != "Viruses":
            c_.scatter([], [], s=12, color=v, label=k)
    c_.legend(frameon=False, fontsize=6.5, loc="upper right", handletextpad=0.1, title="carrier domain", title_fontsize=6.5)
    for i, axx in enumerate(ax):
        axx.text(-0.2 if i else -0.17, 1.02, "abc"[i], transform=axx.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.tight_layout(w_pad=1.2)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"ko_carrier{'' if LEVEL == 2 else '_' + LEVELFILE[LEVEL].split('_')[2]}.{ext}", dpi=300)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", nargs="+", default=["build", "fit"], choices=["build", "fit", "figure"])
    ap.add_argument("--level", type=int, default=2, choices=sorted(LEVELFILE), help="carrier level (2 phylum ... 6 genus)")
    a = ap.parse_args()
    LEVEL = a.level
    if LEVEL != 2:
        OUT = OUT / f"level{LEVEL}"
    OUT.mkdir(parents=True, exist_ok=True)
    if "build" in a.parts:
        build()
    if "fit" in a.parts:
        fit()
    if "figure" in a.parts:
        figure()
