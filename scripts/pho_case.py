#!/usr/bin/env python3
"""R87: phosphate case study. Do the phosphate-regulon genes carry a signal beyond community composition?

R85 found phoR/phoB/phoU/ompR among the KOs where Granite direct beats the five NMF community states. R19/R20 showed
the pst genes track in-situ phosphate. Here: is the part of each gene that community composition does not explain
tied to phosphate, and is that more than for a random prokaryotic KO?

Residuals of the adjusted KO CLR (main-model setup, 1,215 tiles), fitted on all tiles (an association test):
  states    KO ~ OLS on the five Hellinger NMF state fractions (all-tile fit, R85)
  content   KO ~ calibrated genus-content expectation: observed genus shares x gene content per genus (all cruises,
            R80 f_kg), CLR over the KOs, one linear calibration per KO (R82's full-rank content oracle)
Phosphate: in-situ (tile mean, 451 tiles, 12 cruises; log10 max(PO4, 0.02)) and PISCES PO4 (model field, all tiles
with a value; log10 max(PO4, 0.02)).
Association, within cruise: ranks within cruise (cruises with >= 10 tiles with a value), pooled; Spearman-type
correlation of residual and phosphate, and partial on temperature rank. Null = the same for every core prokaryotic KO
(percentile of each focal gene).
  species   as content, at species level (level 7 stash, species in >= 50% of the libraries + other; R81), gene
            content per species from all cruises (cached: data/results/pho_case/species_F.npz)
Granite on the residual: LOCO ridge (32 Granite PCs, cv penalty) predicting the states-residual; held-out R2 (all KOs,
for the percentile).

Outputs: data/results/pho_case/{pho_case.csv (focal genes), all_kos.csv (every KO: the statistics), summary.txt,
         focal_residuals.csv (per tile: species residual of each focal gene, in-situ phosphate, cruise)}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/pho_case.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
from water_mass_test import features  # noqa: E402

SRC = REPO / "data" / "results" / "ko_composition"
OUT = REPO / "data" / "results" / "pho_case"
FOCAL = {
    "K07636": ("phoR", "pho regulon"), "K07657": ("phoB", "pho regulon"), "K02039": ("phoU", "pho regulon"),
    "K07659": ("ompR (pho)", "pho regulon"), "K06217": ("phoH", "pho regulon"),
    "K02040": ("pstS", "pst transport"), "K02037": ("pstC", "pst transport"), "K02038": ("pstA", "pst transport"),
    "K02036": ("pstB", "pst transport"), "K01077": ("phoA", "phosphatase"), "K01113": ("phoD", "phosphatase"),
    "K02044": ("phnD", "phosphonate"), "K02041": ("phnC", "phosphonate"), "K02042": ("phnE", "phosphonate"),
    "K06118": ("sqdB", "P substitution"),
    "K14048": ("ureAB", "urease"), "K01428": ("ureC", "urease"), "K01429": ("ureB", "urease"), "K01430": ("ureA", "urease"),
}  # fmt: skip
LOG: list = []


def say(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def wrank(x, cr, ok):
    """Ranks within cruise, scaled to [-0.5, 0.5]; NaN outside ok."""
    r = np.full(x.shape, np.nan)
    for c in np.unique(cr[ok]):
        m = ok & (cr == c)
        rk = pd.DataFrame(x[m]).rank().to_numpy() if x.ndim == 2 else pd.Series(x[m]).rank().to_numpy()
        r[m] = (rk - 0.5) / m.sum() - 0.5
    return r


def assoc(res, p, temp, cr):
    """Pooled within-cruise rank correlation of each residual column with p, and partial on temperature rank."""
    ok = np.isfinite(p) & np.isfinite(temp)
    keep = np.zeros_like(ok)
    for c in np.unique(cr[ok]):
        if (ok & (cr == c)).sum() >= 10:
            keep |= ok & (cr == c)
    R, P, T = wrank(res, cr, keep)[keep], wrank(p, cr, keep)[keep], wrank(temp, cr, keep)[keep]
    z = lambda a: (a - a.mean(0)) / a.std(0)  # noqa: E731
    Rz, Pz, Tz = z(R), z(P), z(T)
    rho = (Rz * Pz[:, None]).mean(0)
    # partial on temperature
    Rr = Rz - np.outer(Tz, (Rz * Tz[:, None]).mean(0))
    Pr = Pz - Tz * (Pz * Tz).mean()
    part = (Rr * Pr[:, None]).sum(0) / np.sqrt((Rr**2).sum(0) * (Pr**2).sum())
    return rho, part, keep.sum(), len(np.unique(cr[keep]))


def content_residual(Gy, F, ya):
    pg = np.exp(Gy - Gy.max(1, keepdims=True))
    pg /= pg.sum(1, keepdims=True)
    L = np.log(pg @ F.T + 1e-12)
    x = L - L.mean(1, keepdims=True)
    xm, ym = x.mean(0), ya.mean(0)
    sl = ((x - xm) * (ya - ym)).sum(0) / np.maximum(((x - xm) ** 2).sum(0), 1e-12)
    return ya - (ym + sl * (x - xm))


def species_F(d, kos):
    path = OUT / "species_F.npz"
    if path.exists():
        z = np.load(path, allow_pickle=True)
        return z["F"], list(z["taxa"])
    import ko_composition as kc7

    kc7.LEVEL = 7
    b = kc7.build(d, kos)
    F = b["S"].sum(0) / np.maximum(b["D"].sum(0), 1e-12)[None, :]
    np.savez_compressed(path, F=F.astype(np.float32), taxa=np.array(b["genera"], dtype=object))
    return F, b["genera"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    fs = features()
    d = mm.setup("clr_all", fs, ks)
    kos, ya, cr, u = d["kos"], d["ya"], d["cr"], d["unit"]
    nk = len(kos)
    mm.TARGETS["genus_comp"] = SRC / "genus_clr_samples.csv"
    dg = mm.setup("genus_comp", fs, ks)
    Gy = dg["ya"]
    # states residual
    W = pd.read_csv(SRC / "nmf" / "nmf_weights_hel_k5.csv", index_col="tile_key")[[f"c{i}_all" for i in range(1, 6)]]
    assert (W.index == u.index).all()
    A = np.hstack([np.ones((len(W), 1)), W.to_numpy()])
    beta, *_ = np.linalg.lstsq(A, ya, rcond=None)
    res_states = ya - A @ beta
    # content residual
    b = pd.read_pickle(SRC / "hurdle_build.pkl")
    assert b["kos"][:nk] == list(kos) and b["genera"] == list(dg["kos"])
    F = b["S"][:, :nk, :].sum(0) / np.maximum(b["D"].sum(0), 1e-12)[None, :]
    res_content = content_residual(Gy, F, ya)
    F7, taxa7 = species_F(d, kos)
    mm.TARGETS["species_comp"] = SRC / "level7" / "genus_clr_samples.csv"
    d7 = mm.setup("species_comp", fs, ks)
    assert (d7["unit"].index == u.index).all() and list(d7["kos"]) == list(taxa7)
    res_species = content_residual(d7["ya"], F7, ya)
    # phosphate
    temp = u["temperature_c"].to_numpy(float)
    p_insitu = np.log10(np.maximum(u["phosphate_umol_kg"].to_numpy(float), 0.02))
    mf = pd.read_csv(REPO / "data" / "model_fields" / "sample_model_fields.csv", index_col="sample_id")
    rows = d["rows"]
    pis = mf["pisces_po4"].reindex(rows["sample_id"]).set_axis(rows.index).groupby(rows["tile_key"]).mean().reindex(u.index)
    p_pisces = np.log10(np.maximum(pis.to_numpy(float), 0.02))
    say(f"{len(u)} tiles; in-situ phosphate {np.isfinite(p_insitu).sum()}, PISCES {np.isfinite(p_pisces).sum()}; "
        f"PISCES vs in-situ (log, tiles with both) r {pd.Series(p_insitu).corr(pd.Series(p_pisces)):.3f}")  # fmt: skip
    # per-tile species residuals of the focal genes, for the Figure 3c line plot
    fk = [k for k in FOCAL if k in kos]
    ix = [list(kos).index(k) for k in fk]
    pd.DataFrame({"cruise": cr, "phosphate_insitu": u["phosphate_umol_kg"].to_numpy(float), "temperature": temp,
                  **{k: res_species[:, i] for k, i in zip(fk, ix)}}, index=u.index).round(5).to_csv(OUT / "focal_residuals.csv")  # fmt: skip
    t = pd.DataFrame(index=pd.Index(kos, name="ko"))
    dom = pd.read_csv(REPO / "data/results/ko_domain/ko_domain_reads.csv", index_col="ko").reindex(kos)
    t["domain"] = np.select([dom["euk_read_share"] > 0.9, dom["euk_read_share"] <= 0.1], ["eukaryotic", "prokaryotic"], "mixed")
    t["name"] = dom["name"]
    for lab, y in [("raw", ya), ("states", res_states), ("content", res_content), ("species", res_species)]:
        for plab, p in [("insitu", p_insitu), ("pisces", p_pisces)]:
            rho, part, n, nc = assoc(y, p, temp, cr)
            t[f"rho_{lab}_{plab}"], t[f"part_{lab}_{plab}"] = rho, part
            if lab == "raw":
                say(f"  {plab}: {n} tiles in {nc} cruises with >= 10 tiles")
    # Granite on the states residual
    pred, _ = mm.loco(d, res_states, [("granite", "cv")])
    pr = pred[("granite", "cv")]
    t["granite_r2_states_res"] = 1 - ((res_states - pr) ** 2).sum(0) / ((res_states - res_states.mean(0)) ** 2).sum(0)
    rk = pd.read_csv(SRC / "nmf" / "nmf_route_ko.csv", index_col="ko").reindex(kos)
    t["r2_direct"], t["r2_route"], t["ceiling"] = rk["r2_direct"], rk["r2_route_hel_k5"], rk["ceiling"]
    t["direct_minus_route"] = t["r2_direct"] - t["r2_route"]
    t.round(4).to_csv(OUT / "all_kos.csv")
    null = t[t["domain"] == "prokaryotic"]
    cols = ["direct_minus_route", "granite_r2_states_res", "rho_raw_insitu", "rho_states_insitu", "part_states_insitu",
            "rho_content_insitu", "part_content_insitu", "rho_species_insitu", "part_species_insitu", "rho_states_pisces",
            "part_states_pisces", "rho_content_pisces", "rho_species_pisces"]  # fmt: skip
    f = t.loc[[k for k in FOCAL if k in t.index]].copy()
    f.insert(0, "gene", [FOCAL[k][0] for k in f.index])
    f.insert(1, "group", [FOCAL[k][1] for k in f.index])
    for c in cols:
        # percentile within core prokaryotic KOs (for rho: of |rho|... keep signed; report percentile of the signed value)
        f[f"pct_{c}"] = [(null[c] < v).mean() * 100 for v in f[c]]
    f.round(4).to_csv(OUT / "pho_case.csv")
    pd.set_option("display.width", 250)
    say("\nnull, core prokaryotic KOs (n %d): median / 5th / 95th percentile" % len(null))
    for c in cols:
        say(f"  {c:24s} {null[c].median():+.3f} / {null[c].quantile(.05):+.3f} / {null[c].quantile(.95):+.3f}")
    show = ["gene", "group", "direct_minus_route", "granite_r2_states_res", "rho_raw_insitu", "rho_states_insitu",
            "part_states_insitu", "pct_part_states_insitu", "rho_content_insitu", "pct_rho_content_insitu",
            "rho_species_insitu", "pct_rho_species_insitu", "rho_states_pisces", "pct_rho_states_pisces",
            "rho_species_pisces", "pct_rho_species_pisces"]  # fmt: skip
    say("\nfocal genes:")
    say(f[show].round(3).to_string())
    (OUT / "summary.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
