#!/usr/bin/env python3
"""R123: helpers for cluster/amplicon_16s.sbatch (16S rRNA amplicons -> ASVs -> GTDB genera, for the metabarcoding <->
metagenome harmonization test on Bio-GO-SHIP's own 16S runs). Standard library + pandas only (runs in the amplicon env).

  primers <runlist.tsv> <out.tsv>     which known primer pair the reads start with (first 5,000 read pairs of up to 20
                                      runs; primer allowed to start within the first 8 bases); writes FWD, REV and the
                                      hit shares of every candidate; exits non-zero if no pair reaches 50 %
  sintax-gtdb <ssu_all.fna.gz> <out.fa>   GTDB SSU fasta -> SINTAX headers (;tax=d:..,p:..,..,g:..,s:..;)
  sintax-silva <trainset.fa.gz> <out.fa>  DADA2 SILVA toGenus trainset -> SINTAX headers (d..g)
  tables <workdir> <outdir>           ASV table + both classifications -> genus shares per run (GTDB genus at
                                      confidence >= CUTOFF; chloroplast, mitochondria and eukaryote ASVs per SILVA
                                      removed and counted), read counts per step, summary
"""

import gzip
import re
import sys
from pathlib import Path

import pandas as pd

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]", "W": "[AT]", "K": "[GT]", "M": "[AC]",
         "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]", "I": "[ACGT]"}  # fmt: skip
FWD = {"515F-Y (Parada)": "GTGYCAGCMGCCGCGGTAA", "515F (Caporaso)": "GTGCCAGCMGCCGCGGTAA", "341F": "CCTACGGGNGGCWGCAG",
       "27F": "AGAGTTTGATYMTGGCTCAG", "515F-Y short": "GTGYCAGCMGCCGCGG"}  # fmt: skip
REV = {"926R (Parada)": "CCGYCAATTYMTTTRAGTTT", "806R-B (Apprill)": "GGACTACNVGGGTWTCTAAT", "806R (Caporaso)": "GGACTACHVGGGTWTCTAAT",
       "785R": "GACTACHVGGGTATCTAATCC", "907R": "CCGTCAATTCMTTTRAGTTT", "1492R": "GGTTACCTTGTTACGACTT"}  # fmt: skip
CUTOFF = 0.8
PHYLUM_SYN = {"Marinimicrobia_(SAR406_clade)": "Fidelibacterota", "SAR324_clade(Marine_group_B)": "SAR324", "Dadabacteria": "Desulfobacterota",
              "Cyanobacteria": "Cyanobacteriota", "Proteobacteria": "Pseudomonadota", "Actinobacteriota": "Actinomycetota",
              "Crenarchaeota": "Thermoproteota", "Firmicutes": "Bacillota", "Chloroflexi": "Chloroflexota"}  # fmt: skip
RANKS = ["d", "p", "c", "o", "f", "g", "s"]


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def heads(path, n=5000):
    out = []
    with opener(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                out.append(line.strip())
                if len(out) >= n:
                    break
    return out


def primers(runlist, out):
    runs = pd.read_csv(runlist, sep="\t", header=None, names=["run", "r1", "r2"]).head(20)
    pats = {k: re.compile("^.{0,8}?" + "".join(IUPAC[c] for c in v)) for k, v in {**FWD, **REV}.items()}
    rows = []
    for _, r in runs.iterrows():
        s1, s2 = heads(r["r1"]), heads(r["r2"])
        for k, p in pats.items():
            rows.append({"run": r["run"], "primer": k, "in_R1": sum(bool(p.match(x)) for x in s1) / len(s1),
                         "in_R2": sum(bool(p.match(x)) for x in s2) / len(s2)})  # fmt: skip
    T = pd.DataFrame(rows).groupby("primer")[["in_R1", "in_R2"]].median()
    print("median share of reads starting with each primer (within 8 bases):\n" + T.round(3).to_string())
    # among primers within 0.01 of the best hit share, the longest (a shorter variant of the same primer, e.g. 515F-Y
    # short, would leave its last bases on every read)
    pick = lambda d, col: max((k for k in d if T.loc[k, col] >= T.loc[list(d), col].max() - 0.01), key=lambda k: len(d[k]))  # noqa: E731
    f, r = pick(FWD, "in_R1"), pick(REV, "in_R2")
    swapped = T.loc[list(REV), "in_R1"].max() > T.loc[list(REV), "in_R2"].max()
    ok = T.loc[f, "in_R1"] >= 0.5 and T.loc[r, "in_R2"] >= 0.5
    T["chosen"] = T.index.isin([f, r])
    T.to_csv(out, sep="\t")
    print(f"chosen: {f} {FWD[f]} (R1 {T.loc[f, 'in_R1']:.3f}) / {r} {REV[r]} (R2 {T.loc[r, 'in_R2']:.3f})"
          + ("; WARNING: reverse primers are more common in R1 (mixed orientation?)" if swapped else ""))
    Path(out).with_suffix(".env").write_text(f"FWD={FWD[f]}\nREV={REV[r]}\nFWD_NAME='{f}'\nREV_NAME='{r}'\n")
    sys.exit(0 if ok else "no primer pair found in >= 50% of reads: check the reads (already trimmed?) and set FWD/REV")


def clean(x):
    return re.sub(r"[,:;\s]+", "_", x.strip())


def sintax_gtdb(src, out):
    n = 0
    with opener(src) as fh, open(out, "w") as o:
        for line in fh:
            if line.startswith(">"):
                acc, rest = line[1:].split(" ", 1)
                tax = rest.split(" [")[0].strip().split(";")
                lab = ",".join(f"{t[0]}:{clean(t[3:])}" for t in tax if len(t) > 3 and t[0] in RANKS)
                o.write(f">{acc};tax={lab};\n")
                n += 1
            else:
                o.write(line)
    print(f"{out}: {n:,} GTDB SSU sequences")


def sintax_silva(src, out):
    n = 0
    with opener(src) as fh, open(out, "w") as o:
        for line in fh:
            if line.startswith(">"):
                tax = [t for t in line[1:].strip().split(";") if t]
                n += 1
                o.write(f">silva{n};tax=" + ",".join(f"{RANKS[i]}:{clean(t)}" for i, t in enumerate(tax[:6])) + ";\n")
            else:
                o.write(line)
    print(f"{out}: {n:,} SILVA sequences")


def read_sintax(path):
    """vsearch --sintax --tabbedout: label, tax with confidences, strand, tax at cutoff."""
    rows = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        asv = f[0].split(";")[0]
        d = {}
        for part in (f[1].split(",") if len(f) > 1 and f[1] else []):
            m = re.match(r"([a-z]):(.+)\(([\d.]+)\)", part)
            if m:
                d[m.group(1)], d[m.group(1) + "_conf"] = m.group(2), float(m.group(3))
        rows[asv] = d
    return pd.DataFrame.from_dict(rows, orient="index")


def tables(work, outdir):
    work, outdir = Path(work), Path(outdir)
    A = pd.read_csv(work / "asv_table.tsv", sep="\t", index_col=0)
    A.index = A.index.str.split(";").str[0]
    G, S = read_sintax(work / "sintax_gtdb.tsv"), read_sintax(work / "sintax_silva.tsv")
    for c in ("d", "o", "f", "d_conf"):
        S[c] = S.get(c, pd.Series(index=S.index, dtype=object))
    organelle = S["o"].eq("Chloroplast") | S["f"].eq("Mitochondria")
    euk = S["d"].eq("Eukaryota")
    kind = pd.Series("prokaryote", index=A.index)
    kind[kind.index.isin(S.index[organelle])] = "organelle"
    kind[kind.index.isin(S.index[euk])] = "eukaryote"
    G = G.reindex(A.index)
    G["kind"] = kind
    # R124: GTDB's SSU file lacks 16S for some abundant marine lineages (e.g. Actinomarina, mostly MAGs), and SINTAX
    # then places them in an unrelated genus at the cutoff (ASV_5: SILVA Actinomarina 1.00, GTDB "Vibrio" 0.80). A GTDB
    # genus is kept only if its phylum agrees with a confident SILVA phylum (names compared with GTDB suffixes dropped
    # and the clear synonyms mapped), or SILVA has no confident phylum.
    norm = lambda v: v.fillna("").str.replace(r"_[A-Z]+$", "", regex=True).replace(PHYLUM_SYN)  # noqa: E731
    sp = S.reindex(A.index)
    sp_p = norm(sp.get("p", pd.Series(index=A.index, dtype=object))).where(sp.get("p_conf", 0) >= CUTOFF, "")
    G["phylum_conflict"] = (sp_p != "") & G["p"].notna() & (norm(G["p"]) != sp_p)
    genus = G["g"].where((G.get("g_conf", 0) >= CUTOFF) & kind.eq("prokaryote") & ~G["phylum_conflict"])
    G["genus"] = genus
    G.to_csv(outdir / "asv_taxonomy.tsv", sep="\t")
    tot = A.sum()
    by_kind = A.groupby(kind).sum().T
    P = A[kind.eq("prokaryote")]
    gen = P.groupby(genus.reindex(P.index).fillna("unassigned")).sum()
    shares = (gen / P.sum()).T
    shares.to_csv(outdir / "genus_shares.csv.gz")
    steps = pd.read_csv(work / "read_steps.tsv", sep="\t", index_col="run")
    steps["mapped_to_asvs"] = tot.reindex(steps.index)
    steps = steps.join(by_kind)
    steps.to_csv(outdir / "read_steps.tsv", sep="\t")
    pr = P.sum()
    L = [f"{A.shape[1]} runs, {A.shape[0]:,} ASVs; reads per run median (10-90%):"]
    for c in steps.columns:
        v = steps[c].astype(float)
        L.append(f"  {c:<20} {v.median():>9,.0f} ({v.quantile(.1):,.0f}-{v.quantile(.9):,.0f})")
    L.append(f"share of mapped reads: prokaryote {by_kind.get('prokaryote', 0).sum() / tot.sum():.3f}, organelle "
             f"{by_kind.get('organelle', 0).sum() / tot.sum():.3f}, eukaryote {by_kind.get('eukaryote', 0).sum() / tot.sum():.3f}")
    un = shares.get("unassigned", pd.Series(0, index=shares.index))
    pw = A.sum(1) / A.sum().sum()
    L.append(f"GTDB phylum contradicting a confident SILVA phylum (genus dropped): {int(G['phylum_conflict'].sum()):,} ASVs, "
             f"{pw[G['phylum_conflict']].sum():.3f} of mapped reads, {pw[G['phylum_conflict'] & (G.get('g_conf', 0) >= CUTOFF)].sum():.3f} "
             "of them with a GTDB genus at the cutoff")
    L.append(f"prokaryote reads at a GTDB genus (confidence >= {CUTOFF}): median {1 - un.median():.3f}; "
             f"genera {int((gen.drop('unassigned', errors='ignore').sum(1) > 0).sum()):,}; runs with < 5,000 prokaryote reads {(pr < 5000).sum()}")
    top = shares.drop(columns="unassigned", errors="ignore").mean().nlargest(12)
    L.append("top genera (mean share): " + ", ".join(f"{g} {v:.3f}" for g, v in top.items()))
    txt = "\n".join(L)
    (outdir / "summary.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    cmd, *args = sys.argv[1:]
    {"primers": primers, "sintax-gtdb": sintax_gtdb, "sintax-silva": sintax_silva, "tables": tables}[cmd](*args)
