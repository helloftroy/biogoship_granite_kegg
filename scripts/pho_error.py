#!/usr/bin/env python3
"""R89 addendum: simpler versions of the Figure 3c histogram. For every KO, within-cruise rank correlation with in-situ
phosphate (same test as scripts/pho_case.py: assoc, cruises with >= 10 tiles) of
  raw     the KO's adjusted CLR itself (no model)
  error   Granite's held-out prediction error, observed - predicted (32 Granite PCs, ridge, cruise held out; main model)
and the focal genes' percentiles among the 3,179 core prokaryotic KOs.

Outputs: data/results/pho_case/{error_rho.csv, error_summary.txt}
Usage: OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/pho_error.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "scripts")]
import main_model as mm  # noqa: E402
import pho_case as pc  # noqa: E402
from water_mass_test import features  # noqa: E402

OUT = REPO / "data" / "results" / "pho_case"
GROUPS = {"pho regulon": ["K07636", "K07657", "K02039", "K07659"], "pst": ["K02040", "K02037", "K02038", "K02036"],
          "ureAB": ["K14048"], "phnCDE": ["K02041", "K02044", "K02042"]}  # fmt: skip


def main():
    ks = pd.read_csv(REPO / "data" / "targets" / "ko_samples.csv").set_index("sample_key")
    d = mm.setup("clr_all", features(), ks)
    kos, ya, cr, u = d["kos"], d["ya"], d["cr"], d["unit"]
    pred, _ = mm.loco(d, ya, [("granite", "cv")])
    err = ya - pred[("granite", "cv")]
    temp = u["temperature_c"].to_numpy(float)
    p = np.log10(np.maximum(u["phosphate_umol_kg"].to_numpy(float), 0.02))
    t = pd.read_csv(OUT / "all_kos.csv", index_col="ko")[["domain", "rho_species_insitu"]].reindex(kos)
    for lab, y in (("raw", ya), ("error", err)):
        rho, part, n, nc = pc.assoc(y, p, temp, cr)
        t[f"rho_{lab}"], t[f"part_{lab}"] = rho, part
    t.round(4).to_csv(OUT / "error_rho.csv")
    null = t[t["domain"] == "prokaryotic"]
    log = [f"{n} tiles, {nc} cruises; null = {len(null)} core prokaryotic KOs"]
    for c in ("rho_raw", "rho_error", "rho_species_insitu"):
        log.append(f"{c}: null median {null[c].median():+.3f}, 5th pct {null[c].quantile(0.05):+.3f}, 95th {null[c].quantile(0.95):+.3f}")
        for g, k in GROUPS.items():
            v = t.loc[k, c]
            log.append(f"   {g}: " + ", ".join(f"{x:+.3f} (pct {(null[c] < x).mean() * 100:.1f})" for x in v))
    print("\n".join(log))
    (OUT / "error_summary.txt").write_text("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
