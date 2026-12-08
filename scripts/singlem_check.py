#!/usr/bin/env python3
"""R123: is the SingleM pipeline (cluster/singlem_profile.sbatch) giving sound profiles? Run on whatever is profiled so
far (Morrill login node in the biogoship env, or locally on a tar brought back), before the reads of more runs are
deleted.

Per run of data/external/<set>/reads/runs.csv:
  status       profiled (done), failed (pipe.log but no done), not started
  health       Bacteria + Archaea read fraction and SingleM's warning (smf.tsv); markers with hits and OTUs (otu.tsv.gz);
               total prokaryote coverage and the share placed at genus or species (profile.tsv); seconds per Gbp
               (time.txt); error lines in pipe.log
  flags        no smf.tsv; read fraction < 5 %; markers < 80 % of the set median; genus-or-deeper share < 50 %;
               coverage < 20 % of the set median; error lines
  agreement    (where the current pipeline's genus reads exist: data/targets/taxa/ko_by_taxon/<library>/
               level_6_genus_ko_counts.tsv.gz, or the set's ko_pipeline/cov50/<run>/ for external sets)
               prokaryote genera only, both sides renormalised to Bacteria + Archaea; genus names matched exactly or
               with GTDB suffixes dropped (Prochlorococcus_A = Prochlorococcus); per run: share of each side in matched
               genera, Spearman of log shares over matched genera present on both sides, Bray-Curtis on matched genera.
               KO reads weight a genus by gene content and SingleM by marker coverage, so agreement is expected to be
               high in rank, not identical in share.
Outputs: data/results/singlem_check/<set>_runs.csv, <set>_summary.txt
Usage: ~/miniforge3/bin/python3 scripts/singlem_check.py biogoship_public [more sets]
"""

import gzip
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
EXT = REPO / "data" / "external"
STASH = REPO / "data" / "targets" / "taxa" / "ko_by_taxon"
OUT = REPO / "data" / "results" / "singlem_check"
PROK = ("Bacteria", "Archaea")


def base(g):
    return re.sub(r"_[A-Z]+$", "", g)


def singlem_genera(profile):
    """Coverage per genus (genus rows plus their species rows), and the prokaryote total."""
    p = pd.read_csv(profile, sep="\t")
    parts = p["taxonomy"].str.split("; ")
    p["depth"] = parts.str.len() - 1
    p["dom"] = parts.str[1].str.replace("d__", "", regex=False)
    p = p[p["dom"].isin(PROK)]
    total = p["coverage"].sum()
    g = p[p["depth"] >= 6].copy()
    g["genus"] = g["taxonomy"].str.split("; ").str[6].str.replace("g__", "", regex=False)
    return g.groupby("genus")["coverage"].sum(), total


def ko_genera(path):
    t = pd.read_csv(path, sep="\t", usecols=["taxon", "count"])
    parts = t["taxon"].str.split(";")
    t = t[parts.str[0].isin(PROK) & (parts.str.len() >= 6)]
    g = t["taxon"].str.split(";").str[5].str.strip()
    ok = (g != "") & ~g.str.contains(r"_X+$") & ~g.str.lower().str.startswith(("uncultured", "unclassified", "environmental"))
    return t.loc[ok, "count"].groupby(g[ok]).sum()


def agreement(sm, ko):
    a, b = sm / sm.sum(), ko / ko.sum()
    a2, b2 = a.groupby(a.index.map(base)).sum(), b.groupby(b.index.map(base)).sum()
    m = a2.index.intersection(b2.index)
    both = m[(a2[m] > 0) & (b2[m] > 0)]
    x, y = a2[m] / a2[m].sum(), b2[m] / b2[m].sum()
    return {"sm_share_matched": a2[m].sum(), "ko_share_matched": b2[m].sum(), "genera_matched": len(m),
            "spearman_log": spearmanr(np.log(a2[both]), np.log(b2[both]))[0] if len(both) > 5 else np.nan,
            "bray_curtis": 1 - np.minimum(x, y).sum()}  # fmt: skip


def check(s):
    runs = pd.read_csv(EXT / s / "reads" / "runs.csv", dtype=str)
    rows = []
    for _, r in runs.iterrows():
        run, d = r["run_accession"], EXT / s / "singlem" / r["run_accession"]
        row = {"run": run, "sample_id": r["sample_id"], "library": r.get("sample_title", ""), "section": r["section"], "gbp": float(r["base_count"]) / 1e9}
        if not (d / "done").exists():
            row["status"] = "not started"
            if (d / "pipe.log").exists():
                lines = [x for x in (d / "pipe.log").read_text(errors="replace").splitlines() if x.strip()]
                err = [x for x in lines if re.search(r"ERROR|Error|Traceback|Exception|Killed|No space|MemoryError|CRITICAL", x)]
                age_h = (time.time() - (d / "pipe.log").stat().st_mtime) / 3600
                # a run still in progress has a pipe.log that is being written and no error yet
                row["status"] = "running?" if (age_h < 2 and not err) else "failed"
                row["log_age_h"] = round(age_h, 1)
                msg = re.sub(r"^\S+ \S+ (AM|PM) ", "", (err or lines or [""])[-1])
                text = "\n".join(lines)
                if "ExternCalledProcessError" in text:  # keep the program, its exit status and its stderr, not the long command
                    prog = re.search(r"Command \['([^']+)', '([^']+)'", text)
                    code = re.search(r"exit status (-?\d+)", text)
                    # SingleM does not capture diamond's stderr (STDERR was: None); diamond writes it straight into
                    # pipe.log, so show the last lines before the traceback that are not SingleM's own INFO lines
                    tb = next((i for i, x in enumerate(lines) if x.startswith("Traceback")), len(lines))
                    before = [x for x in lines[:tb] if not re.match(r"^\d{4}/\d\d/\d\d .* (INFO|DEBUG):", x)][-4:]
                    msg = (f"{' '.join(prog.groups()) if prog else 'external command'} failed"
                           f"{', exit status ' + code.group(1) if code else ''}; lines before the traceback: "
                           + (" | ".join(x.strip()[:150] for x in before) if before else "(none: last INFO line: "
                              + re.sub(r"^\S+ \S+ (AM|PM) ", "", ([x for x in lines[:tb]] or [""])[-1])[:150] + ")"))
                row["last_log_line"] = msg[:400]
            rows.append(row)
            continue
        row["status"] = "profiled"
        log = (d / "pipe.log").read_text(errors="replace")
        row["error_lines"] = sum(1 for x in log.splitlines() if re.search(r"ERROR|Traceback|Exception", x))
        if (d / "smf.tsv").exists():
            f = pd.read_csv(d / "smf.tsv", sep="\t").iloc[0]
            row["prok_read_pct"] = float(f["read_fraction"])
            row["smf_warning"] = "" if pd.isna(f.get("warning")) else str(f["warning"])
        with gzip.open(d / "otu.tsv.gz", "rt") as fh:
            o = pd.read_csv(fh, sep="\t", usecols=["gene", "coverage"])
        row["markers"], row["otus"] = o["gene"].nunique(), len(o)
        sm, total = singlem_genera(d / "profile.tsv")
        row["prok_coverage"], row["genus_or_deeper"] = total, sm.sum() / total if total else np.nan
        t = dict(x.split("\t") for x in (d / "time.txt").read_text().split("\n") if "\t" in x)
        row["s_per_gbp"] = float(t["pipe_s"]) / row["gbp"]
        # stash folders are named by library, which is the run accession for some cruises (I07N, I09N, P18)
        ko = STASH / str(r["sample_id"]) / "level_6_genus_ko_counts.tsv.gz"
        if not ko.exists():
            ko = STASH / str(row["library"]) / "level_6_genus_ko_counts.tsv.gz"
        if not ko.exists():
            ko = EXT / s / "ko_pipeline" / "cov50" / run / "level_6_genus_ko_counts.tsv.gz"
        if ko.exists() and len(sm):
            row.update(agreement(sm, ko_genera(ko)))
        rows.append(row)
    R = pd.DataFrame(rows)
    P = R[R["status"] == "profiled"].copy()
    if len(P):
        flags = pd.DataFrame(index=P.index)
        flags["no smf"] = P.get("prok_read_pct", pd.Series(np.nan, index=P.index)).isna()
        flags["read fraction < 5%"] = P.get("prok_read_pct", pd.Series(np.nan, index=P.index)) < 5
        flags["markers < 80% of median"] = P["markers"] < 0.8 * P["markers"].median()
        flags["genus-or-deeper < 50%"] = P["genus_or_deeper"] < 0.5
        flags["coverage < 20% of median"] = P["prok_coverage"] < 0.2 * P["prok_coverage"].median()
        flags["error lines"] = P["error_lines"] > 0
        R["flags"] = ""
        R.loc[P.index, "flags"] = flags.apply(lambda v: "; ".join(flags.columns[v.to_numpy()]), axis=1)
    OUT.mkdir(parents=True, exist_ok=True)
    R.to_csv(OUT / f"{s}_runs.csv", index=False)

    L = [f"{s}: {len(R)} runs; " + ", ".join(f"{k} {v}" for k, v in R["status"].value_counts().items())]
    if len(P):
        P = R[R["status"] == "profiled"]
        q = lambda c, f="{:.2f}": (f"{f.format(P[c].median())} ({f.format(P[c].quantile(.1))}-{f.format(P[c].quantile(.9))})"  # noqa: E731
                                   if c in P and P[c].notna().any() else "n/a")  # fmt: skip
        L += [f"median (10-90%) over {len(P)} profiled runs:",
              f"  Bacteria + Archaea read %   {q('prok_read_pct', '{:.1f}')}",
              f"  markers with hits           {q('markers', '{:.0f}')} (max {P['markers'].max()})",
              f"  OTUs                        {q('otus', '{:,.0f}')}",
              f"  prokaryote coverage         {q('prok_coverage', '{:.1f}')}",
              f"  placed at genus or deeper   {q('genus_or_deeper')}",
              f"  pipe s per Gbp              {q('s_per_gbp', '{:.0f}')}",
              f"  runs with SingleM warnings  {(P.get('smf_warning', pd.Series('', index=P.index)).fillna('') != '').sum()}"]  # fmt: skip
        fl = R.loc[R["flags"].fillna("") != "", ["run", "library", "section", "flags"]]
        L.append(f"flagged runs: {len(fl)}")
        L += ["  " + " | ".join(map(str, v)) for v in fl.to_numpy()[:40]]
        if "spearman_log" in P and P["spearman_log"].notna().any():
            A = P[P["spearman_log"].notna()]
            L += [f"agreement with the current KO-pipeline genus reads ({len(A)} runs with both):",
                  f"  SingleM share in matched genera   {q('sm_share_matched')}",
                  f"  KO share in matched genera        {q('ko_share_matched')}",
                  f"  genera matched                    {q('genera_matched', '{:.0f}')}",
                  f"  Spearman of log shares            {q('spearman_log')}",
                  f"  Bray-Curtis (matched genera)      {q('bray_curtis')}",
                  "  lowest Spearman: " + ", ".join(f"{a} {b:.2f}" for a, b in A.nsmallest(5, "spearman_log")[["library", "spearman_log"]].to_numpy())]  # fmt: skip
        agg = {"n": ("run", "size"), "prok": ("prok_read_pct", "median")}
        if "spearman_log" in P and P["spearman_log"].notna().any():
            agg["rho"] = ("spearman_log", "median")
        L.append("by section: " + P.groupby("section").agg(**agg).round(2).to_string().replace("\n", "\n  "))
        if "spearman_log" not in P or P["spearman_log"].isna().all():
            L.append("agreement: no KO-pipeline genus reads on disk for this set (tar the singlem folder back for it)")
    F = R[R["status"].isin(["failed", "running?"])]
    if len(F):
        nf, nr = int((F["status"] == "failed").sum()), int((F["status"] == "running?").sum())
        L.append(f"not done but started: {len(F)}: {nf} failed"
                 + (f", {nr} with a log written in the last 2 h and no error (still running if a job is active)" if nr else ""))
        for (st, msg), g in F.groupby(["status", "last_log_line"]):
            L.append(f"  [{st}] x{len(g)} ({', '.join(g['run'].head(3))}{', ...' if len(g) > 3 else ''}): {msg}")
    txt = "\n".join(L)
    (OUT / f"{s}_summary.txt").write_text(txt + "\n")
    print(txt + "\n")


if __name__ == "__main__":
    for s in sys.argv[1:] or ["biogoship_public"]:
        check(s)
