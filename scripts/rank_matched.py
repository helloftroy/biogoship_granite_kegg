#!/usr/bin/env python3
"""R125: rank-matched units for comparing (and later mapping) 16S amplicon and SingleM profiles.

Problem (R124): 44% of 16S prokaryote reads have no GTDB genus, mostly because GTDB splits lineages by whole-genome
distance (SAR11, Prochlorococcus) where a ~370 bp V4-V5 fragment cannot tell the genera apart. Comparing at genus then
drops or misplaces those reads on one side only.

Units. Each 16S ASV is placed at its deepest confident GTDB node (SINTAX confidence >= 0.8 at every rank down to it; an
ASV whose GTDB phylum contradicts SILVA keeps only its domain). The GTDB tree is then cut top-down using the 16S reads
pooled over all runs: a node is split into its children when >= TAU of the 16S reads in its subtree are resolved below
it, otherwise it becomes a unit (its whole subtree collapsed). Reads stopping above a unit (at a split node) are left
out on both sides. SingleM profiles (the same GTDB release, r232) are summed onto the units: every profile row goes to
its unit ancestor-or-self; rows above a unit are left out; rows in branches the 16S never reaches have no unit and are
reported as SingleM-only. The units come from the 16S data they are applied with; another 16S set (other primers or
communities) gets its own cut.

Comparison on the paired Bio-GO-SHIP samples (as scripts/amplicon_vs_singlem.py, genus level = the no-rank version):
per sample, each side's share in units present on the other, Spearman of log shares, Bray-Curtis; per unit (in >= 50% of
pairs on both sides), Spearman across samples, pooled and within cruise, and the 16S / SingleM share ratio.
Outputs: data/results/rank_matched/{units.csv, unit_shares_16s.csv.gz, unit_shares_singlem.csv.gz, pairs.csv,
units_compared.csv, summary.txt}. unit_shares_singlem covers every profiled Bio-GO-SHIP run (paired or not), for the
Granite test.
Usage: ~/miniforge3/bin/python3 scripts/rank_matched.py [--tau 0.8]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts")]
from amplicon_16s import CUTOFF, RANKS, read_sintax  # noqa: E402
from singlem_check import agreement  # noqa: E402

EXT = REPO / "data" / "external"
AMP = EXT / "biogoship_16s" / "amplicon"
OUT = REPO / "data" / "results" / "rank_matched"
DEPTH = 6  # d p c o f g
XW_AGREE, XW_MIN_READS, XW_MIN_ASVS = 0.9, 1000, 3


def silva_prefixes(S, asv):
    """SILVA path prefixes of an ASV at confident ranks, deepest first."""
    parts = []
    for rk in RANKS[:DEPTH]:
        if rk not in S or pd.isna(S.at[asv, rk]) or not S.at[asv, rk + "_conf"] >= CUTOFF:
            break
        parts.append(f"{rk}:{S.at[asv, rk]}")
    return [";".join(parts[:i]) for i in range(len(parts), 1, -1)]  # below domain only


def asv_paths(report=None):
    """Deepest confident GTDB path per prokaryote ASV, as 'd__X;p__Y;...'.

    GTDB SINTAX is weak where GTDB holds few 16S for a lineage (SAR11: ASV_3, 6% of reads, phylum confidence 0.57;
    Actinomarina misread as Vibrio). A SILVA -> GTDB crosswalk is learned from ASVs both place confidently (GTDB path
    below domain, no phylum conflict): for each SILVA prefix (phylum ... genus), the deepest GTDB node holding >= XW_AGREE
    of those ASVs' reads, if they total >= XW_MIN_READS from >= XW_MIN_ASVS ASVs. An ASV whose GTDB path is shallower
    than the crosswalk target of its deepest supported SILVA prefix (or contradicts SILVA's phylum) takes that target,
    provided it extends the ASV's own GTDB path (or the GTDB path is domain only / in conflict)."""
    G, S = read_sintax(AMP / "sintax_gtdb.tsv"), read_sintax(AMP / "sintax_silva.tsv")
    t = pd.read_csv(AMP / "asv_taxonomy.tsv", sep="\t", index_col=0)
    S = S.reindex(t.index)
    n = pd.read_csv(AMP / "asv_table.tsv.gz", sep="\t", index_col=0).sum(1)
    # names GTDB uses at each rank (any confidence), to know where a SILVA name can be compared with GTDB's
    vocab = {rk: set(G[rk].dropna()) for rk in ("p", "c", "o") if rk in G}
    gp, conflict = {}, {}
    for asv in t.index[t["kind"].eq("prokaryote")]:
        if asv not in G.index:
            continue
        parts, bad = [], bool(t.at[asv, "phylum_conflict"])
        for rk in RANKS[:DEPTH]:
            name = G.at[asv, rk] if rk in G else np.nan
            conf = G.at[asv, rk + "_conf"] if rk + "_conf" in G else np.nan
            if pd.isna(name) or not conf >= CUTOFF or (rk == "p" and bad):
                break
            sname = S.at[asv, rk] if (asv in S.index and rk in S) else np.nan
            sconf = S.at[asv, rk + "_conf"] if (asv in S.index and rk + "_conf" in S) else np.nan
            # class / order: a confident SILVA name that GTDB also uses, and GTDB says otherwise -> stop above
            if rk in ("c", "o") and sconf >= CUTOFF and sname in vocab.get(rk, ()) and sname != name:
                bad = True
                break
            parts.append(f"{rk}__{name}")
        if parts:
            gp[asv], conflict[asv] = ";".join(parts), bad
    gp, conflict = pd.Series(gp), pd.Series(conflict)
    Sx = S.reindex(gp.index)  # noqa: F841
    pref = {a: silva_prefixes(S, a) for a in gp.index}
    # crosswalk
    calib = [a for a in gp.index if gp[a].count(";") >= 1 and not conflict[a]]
    acc = {}
    for a in calib:
        for sp in pref[a]:
            acc.setdefault(sp, []).append(a)
    xw = {}
    for sp, asvs in acc.items():
        w = n.reindex(asvs).fillna(0)
        if w.sum() < XW_MIN_READS or len(asvs) < XW_MIN_ASVS:
            continue
        target = ""
        for depth in range(1, DEPTH + 1):
            nodes = gp[asvs].str.split(";").str[:depth].str.join(";")
            nodes = nodes[gp[asvs].str.count(";") + 1 >= depth]  # ASVs GTDB places at least this deep
            wd = w[nodes.index]
            if wd.sum() < XW_MIN_READS or len(nodes) < XW_MIN_ASVS:
                break
            share = wd.groupby(nodes).sum() / wd.sum()
            if share.max() >= XW_AGREE:
                target = share.idxmax()
            else:
                break
        if target:
            xw[sp] = target
    out, changed = gp.copy(), []
    for a in gp.index:
        tgt = next((xw[sp] for sp in pref[a] if sp in xw), None)
        if tgt is None or tgt.count(";") <= gp[a].count(";"):
            continue
        if conflict[a] or gp[a].count(";") == 0 or tgt.startswith(gp[a] + ";"):
            out[a] = tgt
            changed.append(a)
    if report is not None:
        report.update({"conflicts": int(conflict.sum()), "conflict_reads": n.reindex(conflict.index[conflict]).sum() / n.reindex(gp.index).sum(),
                       "crosswalk_entries": len(xw), "asvs_changed": len(changed),
                       "reads_changed": n.reindex(changed).sum() / n.reindex(gp.index).sum(),
                       "examples": {sp: xw[sp] for sp in sorted(xw, key=lambda k: -n.reindex(acc[k]).sum())[:12]}})  # fmt: skip
    return out


def cut(weights, tau, sm_weights=None, min_child=0.001):
    """weights: Series path -> 16S reads stopping there; sm_weights: Series path -> pooled SingleM shares. A node is split
    into its children when >= tau of the 16S reads in its subtree are resolved below it AND (if sm_weights) >= tau of the
    SingleM coverage in its subtree lies in children that hold >= min_child of the node's 16S reads; otherwise it is a
    unit. Returns the unit paths."""
    def subtree(w, node):
        return w[(w.index == node) | w.index.str.startswith(node + ";")]

    def child(paths, depth):
        return paths.str.split(";").str[:depth + 1].str.join(";")

    units, todo = [], sorted({p.split(";")[0] for p in weights.index})
    while todo:
        node = todo.pop()
        sub = subtree(weights, node)
        depth = node.count(";") + 1
        below = sub[sub.index.str.count(";") + 1 > depth]
        split = depth < DEPTH and sub.sum() > 0 and below.sum() / sub.sum() >= tau
        if split and sm_weights is not None:
            kids16 = below.groupby(child(below.index, depth)).sum()
            seen = set(kids16.index[kids16 >= min_child * sub.sum()])
            sms = subtree(sm_weights, node)
            smb = sms[sms.index.str.count(";") + 1 > depth]
            if sms.sum() > 0:
                split = smb[child(smb.index, depth).isin(seen)].sum() / sms.sum() >= tau
        if split:
            todo += sorted(set(child(below.index, depth)))
        else:
            units.append(node)
    return sorted(units)


def to_units(path_values, units):
    """Sum values over paths onto units (ancestor-or-self); returns (unit shares of the total placed, share placed,
    share in branches without a unit, share above a unit)."""
    us = sorted(units, key=lambda u: -u.count(";"))
    out, above, none = {}, 0.0, 0.0
    for p, v in path_values.items():
        u = next((u for u in us if p == u or p.startswith(u + ";")), None)
        if u is not None:
            out[u] = out.get(u, 0.0) + v
        elif any(u.startswith(p + ";") for u in us):
            above += v
        else:
            none += v
    s = pd.Series(out, dtype=float)
    tot = s.sum() + above + none
    return s / s.sum() if s.sum() else s, s.sum() / tot if tot else np.nan, none / tot if tot else np.nan, above / tot if tot else np.nan


def singlem_paths(profile):
    p = pd.read_csv(profile, sep="\t")
    parts = p["taxonomy"].str.split("; ")
    p = p[parts.str[1].isin(["d__Bacteria", "d__Archaea"])]
    path = p["taxonomy"].str.split("; ").apply(lambda v: ";".join(v[1:DEPTH + 1]))
    return p["coverage"].groupby(path).sum()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tau", type=float, default=0.8)
    ap.add_argument("--no-sm-cut", action="store_true", help="cut on the 16S side only")
    a = ap.parse_args()
    A = pd.read_csv(AMP / "asv_table.tsv.gz", sep="\t", index_col=0)
    rep = {}
    paths = asv_paths(rep)
    A = A.loc[A.index.intersection(paths.index)]
    w = A.sum(1).groupby(paths.reindex(A.index)).sum()
    sm_dir = EXT / "biogoship_public" / "singlem"
    sm_runs = [d for d in sorted(sm_dir.iterdir()) if (d / "done").exists()]
    smp = {d.name: singlem_paths(d / "profile.tsv") for d in sm_runs}
    sm_pool = pd.DataFrame({k: v / v.sum() for k, v in smp.items()}).fillna(0).mean(1)
    units = cut(w, a.tau, sm_pool if not a.no_sm_cut else None)
    depth_name = {i + 1: r for i, r in enumerate(["domain", "phylum", "class", "order", "family", "genus"])}

    # 16S unit shares per run
    by_path = A.groupby(paths.reindex(A.index)).sum()
    U16, placed16 = {}, {}
    for run in by_path.columns:
        s, pl, _, _ = to_units(by_path[run], units)
        U16[run], placed16[run] = s, pl
    U16 = pd.DataFrame(U16).T.fillna(0)

    # SingleM unit shares for every profiled Bio-GO-SHIP run
    USM, sm_stats = {}, {}
    for run, v in smp.items():
        s, pl, none, above = to_units(v, units)
        USM[run], sm_stats[run] = s, (pl, none, above)
    USM = pd.DataFrame(USM).T.fillna(0)
    SMS = pd.DataFrame(sm_stats, index=["placed", "no_unit", "above_unit"]).T

    U = pd.DataFrame({"unit": units, "rank": [depth_name[u.count(";") + 1] for u in units]})
    U["share_16s_reads"] = [U16[u].mean() if u in U16 else 0 for u in units]
    U["share_singlem"] = [USM[u].mean() if u in USM else 0 for u in units]
    U = U.sort_values("share_16s_reads", ascending=False)
    OUT.mkdir(parents=True, exist_ok=True)
    U.to_csv(OUT / "units.csv", index=False)
    U16.to_csv(OUT / "unit_shares_16s.csv.gz")
    USM.to_csv(OUT / "unit_shares_singlem.csv.gz")

    # paired comparison
    s = pd.read_csv(EXT / "biogoship_16s" / "samples.csv")
    s = s[s["run_accession"].isin(U16.index) & s["metagenome_run"].isin(USM.index)]
    rows = []
    for _, r in s.iterrows():
        x, y = U16.loc[r["run_accession"]], USM.loc[r["metagenome_run"]]
        row = {"sample_id": r["sample_id"], "section": r["section"], "placed_16s": placed16[r["run_accession"]],
               "placed_sm": SMS.at[r["metagenome_run"], "placed"], "sm_no_unit": SMS.at[r["metagenome_run"], "no_unit"]}  # fmt: skip
        row.update(agreement(x[x > 0], y[y > 0]))
        rows.append(row)
    P = pd.DataFrame(rows)
    P.to_csv(OUT / "pairs.csv", index=False)
    X = U16.loc[s["run_accession"]].set_axis(s["sample_id"].to_numpy())
    Y = USM.loc[s["metagenome_run"]].set_axis(s["sample_id"].to_numpy())
    sec = s.set_index("sample_id")["section"]
    C = []
    for u in X.columns.intersection(Y.columns):
        ok = (X[u] > 0) & (Y[u] > 0)
        if ok.mean() < 0.5:
            continue
        within = [spearmanr(X.loc[ok & (sec == c), u], Y.loc[ok & (sec == c), u])[0] for c in sec.unique() if (ok & (sec == c)).sum() >= 15]
        C.append({"unit": u, "rank": depth_name[u.count(";") + 1], "pairs_both": int(ok.sum()), "mean_16s": X[u].mean(),
                  "mean_sm": Y[u].mean(), "ratio_16s_over_sm": X[u].mean() / Y[u].mean(),
                  "spearman_pooled": spearmanr(X.loc[ok, u], Y.loc[ok, u])[0], "spearman_within_cruise": np.nanmedian(within) if within else np.nan})  # fmt: skip
    C = pd.DataFrame(C).sort_values("mean_sm", ascending=False)
    C.to_csv(OUT / "units_compared.csv", index=False)

    q = lambda v, f="{:.2f}": f"{f.format(v.median())} ({f.format(v.quantile(.1))}-{f.format(v.quantile(.9))})"  # noqa: E731
    L = [f"GTDB placement contradicting SILVA at phylum, class or order (truncated above): {rep['conflicts']:,} ASVs, "
         f"{rep['conflict_reads']:.3f} of prokaryote 16S reads"]
    L += [f"SILVA -> GTDB crosswalk: {rep['crosswalk_entries']} SILVA prefixes; {rep['asvs_changed']:,} ASVs moved deeper or "
         f"corrected ({rep['reads_changed']:.3f} of prokaryote 16S reads)",
         "  e.g. " + "\n  e.g. ".join(f"{k.split(';')[-1]} -> {v.split(';')[-1]}" for k, v in list(rep["examples"].items())[:8])]
    L += [f"tau {a.tau}{' (16S side only)' if a.no_sm_cut else ' (both sides)'}: {len(units)} units from {A.shape[1]} 16S runs ({', '.join(f'{k} {v}' for k, v in U['rank'].value_counts().items())})",
         f"16S prokaryote reads placed in a unit, per run: {q(pd.Series(placed16))}",
         f"SingleM prokaryote coverage placed in a unit, per run ({len(SMS)} runs): {q(SMS['placed'])}; in branches the 16S never "
         f"reaches {q(SMS['no_unit'])}; above a unit {q(SMS['above_unit'])}",
         "largest units (mean share 16S / SingleM):"]  # fmt: skip
    L += [f"  {r.unit.split(';')[-1]:<28} {r.rank:<7} {r.share_16s_reads:.3f} / {r.share_singlem:.3f}" for r in U.head(15).itertuples()]
    L += [f"paired samples: {len(P)} ({', '.join(f'{k} {v}' for k, v in P['section'].value_counts().items())}); per sample, median (10-90%):",
          f"  16S share in units the SingleM side has   {q(P['sm_share_matched'])}",
          f"  SingleM share in units the 16S side has   {q(P['ko_share_matched'])}",
          f"  units on both sides                       {q(P['genera_matched'], '{:.0f}')}",
          f"  Spearman of log shares                    {q(P['spearman_log'])}",
          f"  Bray-Curtis                               {q(P['bray_curtis'])}",
          f"per unit ({len(C)} units on both sides in >= 50% of pairs): Spearman across samples pooled {q(C['spearman_pooled'])}, "
          f"within cruise {q(C['spearman_within_cruise'].dropna())}; 16S / SingleM ratio {q(C['ratio_16s_over_sm'])}",
          C.head(15).round(3).assign(unit=lambda d: d["unit"].str.split(";").str[-1]).to_string(index=False)]  # fmt: skip
    txt = "\n".join(L)
    (OUT / "summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
