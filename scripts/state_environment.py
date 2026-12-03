#!/usr/bin/env python3
"""R89-style addendum (state naming): physical / oceanographic profile of each joint k = 8 state, to name states by
their environment rather than by their taxa.

Per state, over Bio-GO-SHIP tiles: fraction-weighted mean and the median over tiles where the state is >= 0.5 of the
row ("dominant") of in-situ temperature, phosphate, nitrate+nitrite, salinity (GLORYS so), mixed-layer depth (GLORYS
mlotst), PISCES chlorophyll, nitrate, phosphate, iron, NPP, |latitude| and distance to the nearest coast (Natural Earth
110 m land, km; small islands are missing, so Tara island distances are overstated). Model fields are means over the samples in a tile. External rows (Tara, EMO BON, JGI) have no model
fields; for them the share of each state's total weight by dataset and section is reported.

Outputs: data/results/joint_nmf/{state_environment.csv, state_environment.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/state_environment.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts"), str(REPO / "figures")]
import main_model as mm  # noqa: E402
from make_cruise_line import land_rings  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "joint_nmf"
ORDER = ["c4", "c5", "c1", "c3", "c2", "c7", "c6", "c8"]
NAMES = {"c4": "Tropical surface", "c5": "Prochlorococcus", "c1": "Oligotrophic gyre", "c3": "?", "c2": "Cold productive",
         "c7": "Coastal Syn. / Ostreo.", "c6": "European coastal", "c8": "Upwelling Roseobacter"}  # fmt: skip
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]


def coast_km(lat, lon, tree):
    d, _ = tree.query(xyz(lat, lon))
    return 6371.0 * 2 * np.arcsin(np.minimum(d / 2, 1))


def main():
    W = pd.read_csv(OUT / "weights_k8.csv", index_col="__row")
    ring_pts = np.vstack([r for r in land_rings()])
    tree = cKDTree(xyz(ring_pts[:, 1], ring_pts[:, 0]))

    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    u, rows = d["unit"], d["rows"]
    mf = pd.read_csv(REPO / "data" / "model_fields" / "sample_model_fields.csv", index_col="sample_id")
    mcols = {"glorys_so": "salinity", "glorys_mlotst": "MLD_m", "pisces_chl": "chl_mg_m3", "pisces_no3": "NO3_pisces",
             "pisces_po4": "PO4_pisces", "pisces_fe": "Fe_pisces_nM", "pisces_nppv": "NPP_pisces"}  # fmt: skip
    m = mf[list(mcols)].reindex(rows["sample_id"]).set_axis(rows.index).groupby(rows["tile_key"]).mean().reindex(u.index)
    E = pd.DataFrame({"SST_insitu": u["temperature_c"].to_numpy(float), "PO4_insitu": u["phosphate_umol_kg"].to_numpy(float),
                      "NO3_insitu": u["nitrate_nitrite_umol_l"].to_numpy(float), "abs_lat": u["sample_lat"].abs().to_numpy(float),
                      "coast_km": coast_km(u["sample_lat"].to_numpy(float), u["sample_lon"].to_numpy(float), tree)},
                     index=u.index)  # fmt: skip
    E = E.join(m.rename(columns=mcols))
    E.index = [f"BGS|{i}" for i in E.index]
    B = W.loc[W["set"] == "Bio-GO-SHIP"]
    E = E.reindex(B.index)
    F = B[ORDER]

    out = []
    for c in ORDER:
        w = F[c].to_numpy()
        dom = w >= 0.5
        row = {"state": c, "name": NAMES[c], "bgs_weight": w.sum(), "n_dominant": int(dom.sum())}
        for v in E.columns:
            x = E[v].to_numpy(float)
            ok = np.isfinite(x)
            row[f"{v}_wmean"] = np.sum(w[ok] * x[ok]) / np.sum(w[ok]) if w[ok].sum() > 0 else np.nan
            row[f"{v}_dom_median"] = np.nanmedian(x[dom & ok]) if (dom & ok).any() else np.nan
        # cruises where the state is dominant
        sec = B.loc[dom, "section"].value_counts()
        row["dominant_cruises"] = "; ".join(f"{k} {v}" for k, v in sec.head(5).items())
        # share of total weight by dataset (all rows)
        tot = W.groupby("set")[c].sum()
        row["weight_share_by_set"] = "; ".join(f"{k} {v / tot.sum():.2f}" for k, v in tot.sort_values(ascending=False).items())
        ext = W[W["set"] != "Bio-GO-SHIP"]
        es = ext.groupby("section")[c].mean().sort_values(ascending=False)
        row["top_external_sections_meanfrac"] = "; ".join(f"{k} {v:.2f}" for k, v in es.head(4).items())
        out.append(row)
    T = pd.DataFrame(out)
    T.round(3).to_csv(OUT / "state_environment.csv", index=False)
    show = ["SST_insitu", "PO4_insitu", "NO3_insitu", "salinity", "MLD_m", "chl_mg_m3", "Fe_pisces_nM", "NPP_pisces", "abs_lat", "coast_km"]
    for kind in ("wmean", "dom_median"):
        say(f"Bio-GO-SHIP, {kind}:")
        say(T[["state", "name", "n_dominant"] + [f"{v}_{kind}" for v in show]].set_axis(
            ["state", "name", "n_dom"] + show, axis=1).round(3).to_string(index=False))
        say()
    for r in out:
        say(f"{r['state']} {r['name']}: dominant cruises {r['dominant_cruises']}")
        say(f"   weight by set: {r['weight_share_by_set']}; top external sections: {r['top_external_sections_meanfrac']}")
    # within-cruise association: mean over cruises (>= 10 tiles) of Spearman(state fraction, variable)
    say()
    say("Within-cruise Spearman of state fraction with each variable (median over cruises with >= 10 tiles; n cruises):")
    E2 = E.join(B[["section"]])
    rr = {}
    for c in ORDER:
        r = {}
        for v in show:
            vals = []
            for _, g in E2.join(F[c]).groupby("section"):
                g = g[[v, c]].dropna()
                if len(g) >= 10 and g[v].nunique() > 2 and g[c].std() > 0:
                    vals.append(g[v].rank().corr(g[c].rank()))
            r[v] = np.median(vals) if vals else np.nan
        rr[c] = r
    say(pd.DataFrame(rr).T.rename(index=NAMES).round(2).to_string())
    # external rows: lat, coast distance, month, weighted by state fraction
    say()
    say("External rows (Tara, EMO BON, JGI), fraction-weighted |lat|, coast distance (km) and share of weight in rows < 50 km from coast:")
    X = W[W["set"] != "Bio-GO-SHIP"].copy()
    sm = pd.concat([pd.read_csv(REPO / "data" / "external" / "targets" / f"{s}_samples.csv") for s in ("tara_pacific", "emo_bon", "jgi_flinkstrom")])
    loc = sm.groupby("section")[["lat", "lon"]].median()
    X = X.join(loc, on="section")
    X["coast_km"] = coast_km(X["lat"].to_numpy(float), X["lon"].to_numpy(float), tree)
    for c in ORDER:
        w = X[c].to_numpy()
        say(f"   {c} {NAMES[c]}: |lat| {np.sum(w * X['lat'].abs()) / w.sum():.1f}, coast {np.sum(w * X['coast_km']) / w.sum():.0f} km, "
            f"< 50 km share {w[X['coast_km'] < 50].sum() / w.sum():.2f}, external weight {w.sum():.1f}")
    (OUT / "state_environment.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
