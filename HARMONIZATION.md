# 16S ↔ metagenome harmonization: decisions and how to change them

This file records how the coverage project puts 16S amplicon profiles and metagenome (SingleM) profiles on one scale,
and how that will be tested with Granite. Results are in RESULTS.md R123–R125; this file holds the *choices*, why each
was made, what else was possible, and where to change it.

Status (2026-12-09): built and checked on Bio-GO-SHIP: 462 16S runs (I07N-2018, I09N-2016) and 100 pairs with a
SingleM profile so far. Not yet applied to any external set, and not yet tested with Granite.

## The pipeline at a glance

```
16S reads ──cutadapt / vsearch──▶ ASVs ──SINTAX──▶ GTDB r232 path + SILVA 138.2 path
                                                     │  (1) consistency check
                                                     │  (2) SILVA → GTDB crosswalk
                                                     ▼
                                     deepest trusted GTDB node per ASV
                                                     │  (3) two-sided tree cut  ◀── SingleM profiles (GTDB r232)
                                                     ▼
                              units (mixed ranks) ──▶ 16S unit shares, SingleM unit shares
```

| Step | Code | Outputs |
|---|---|---|
| Reads → ASVs → SINTAX | `cluster/amplicon_16s.sbatch`, `scripts/amplicon_16s.py` | `data/external/<set>/amplicon/` |
| Genus (no-rank) comparison | `scripts/amplicon_vs_singlem.py` | `data/results/amplicon_vs_singlem/` |
| Rank-matched units | `scripts/rank_matched.py` | `data/results/rank_matched/` |

## Why two 16S references (SILVA and GTDB)

Both are used only for the 16S amplicons. SingleM's metagenome profiles use GTDB alone, inside its metapackage.
- **GTDB SSU (r232)** gives the 16S the same names as SingleM, which matching needs.
- **SILVA 138.2** covers what GTDB's 16S file lacks:
  - chloroplast, mitochondria and eukaryote sequences, for the filter (A4);
  - many marine lineages known only from MAGs, without 16S, which GTDB SINTAX then misplaces (B2);
  - SAR11, where GTDB SINTAX is unsure even at phylum (B3).

SILVA alone would not work, because its names do not match SingleM's (SAR11 "Clade Ia" against GTDB genera). A
translation would be needed anyway, and the crosswalk (B3) is that translation, learned from the data.

## Decisions

### A. Amplicon processing (`amplicon_16s.sbatch`, `amplicon_16s.py`)

| # | Decision | Current value | Why | Alternatives | To change |
|---|---|---|---|---|---|
| A1 | Primers from the reads | Detected per set from known pairs; the longest primer within 0.01 of the best share wins | Primers are not in the run metadata | Fix per study from the paper | `FWD`/`REV` env vars; the `FWD`/`REV` dicts in `amplicon_16s.py` |
| A2 | Denoising | vsearch UNOISE3 (minsize 8, alpha 2), uchime3 de novo; reads mapped back at 97% | One conda env, no R; fast | DADA2 (per-run error models) | `amplicon_16s.sbatch` step 3 |
| A3 | Read filters | Merge overlap ≥ 20 with ≤ 10 mismatches; expected errors ≤ 1; length ≥ 200 | Standard for 2×300 | Looser maxee for low-quality runs | `per_run()` in the sbatch |
| A4 | 18S / organelles | SILVA flags Eukaryota, Chloroplast and Mitochondria; they are removed and counted | GTDB has no organelles or eukaryotes | PR2 for the 18S part (not merged with 515F-Y/926R on 2×300) | `tables()` |
| A5 | Classifier and cutoff | SINTAX, confidence 0.8, at every rank | Usual high-precision setting | 0.5 names 0.74 of reads instead of 0.57, with more errors (R124) | `CUTOFF` in `amplicon_16s.py` |
| A6 | Reference for names | GTDB SSU of the SingleM release (r232) | The same names as SingleM | SILVA only (names 0.46 of reads at genus) | setup mode of the sbatch |

### B. Placing ASVs on the GTDB tree (`rank_matched.asv_paths`)

| # | Decision | Current value | Why | Alternatives | To change |
|---|---|---|---|---|---|
| B1 | GTDB path per ASV | Deepest rank whose SINTAX confidence is ≥ 0.8 at every rank above it | Keeps what GTDB is sure of | Best-hit identity thresholds (e.g. ≥ 94.5% for genus) | `asv_paths` |
| B2 | Consistency with SILVA | The GTDB path is cut above any rank where it contradicts a confident SILVA name: phylum always (synonyms mapped in `PHYLUM_SYN`); class or order where the SILVA name is also a GTDB name | GTDB SINTAX misplaces lineages with few GTDB 16S: Actinomarina as "Vibrio"; SAR11 in Gammaproteobacteria. Affects 1,139 ASVs, 0.159 of reads | Trust GTDB alone; or BLAST-check top hits | `PHYLUM_SYN` in `amplicon_16s.py`; `vocab` check in `asv_paths` |
| B3 | SILVA → GTDB crosswalk | Learned from ASVs both place confidently. Target = the deepest GTDB node holding ≥ 90% of the reads of ASVs GTDB places that deep (≥ 1,000 reads, ≥ 3 ASVs). It is used when it extends the ASV's own path, or when that path is domain-only or in conflict | GTDB SINTAX is weak where GTDB has few 16S (SAR11 ASV_3, 6% of reads: phylum confidence 0.57). Moves 1,796 ASVs, 0.40 of reads | A fixed hand-made SILVA ↔ GTDB table; GTDB's own SILVA mapping (genome-based) | `XW_AGREE`, `XW_MIN_READS`, `XW_MIN_ASVS` in `rank_matched.py` |

**Caveat on B3.** The crosswalk is learned from the ASVs GTDB *can* classify. If those differ from the rest of the SILVA
clade, the target may be too deep. Example: SILVA Clade Ia → g__Pelagibacter rests on the Clade Ia ASVs GTDB places;
the rest are assumed to belong there too. Check by raising `XW_AGREE` to 0.95, or by capping targets at family.

### C. Common units (`rank_matched.cut`)

| # | Decision | Current value | Why | Alternatives | To change |
|---|---|---|---|---|---|
| C1 | Unit definition | Top-down cut of the GTDB tree. A node is split when ≥ τ of the 16S reads under it are resolved below it, AND ≥ τ of the pooled SingleM coverage under it lies in children holding ≥ 0.1% of its 16S reads. Otherwise the node is a unit | Units both sides can see. Cutting on 16S only left 0.16 of SingleM coverage in branches without a unit (R125) | 16S-only cut (`--no-sm-cut`); a fixed rank (family) | `--tau`, `min_child`, `--no-sm-cut` |
| C2 | τ | 0.8 | Each split may leave ≤ 20% of a node's reads behind; with τ = 0.8 both sides keep about 0.9 | Lower τ: more, finer units, fewer reads placed | `--tau` |
| C3 | Reads stopping above a unit | Left out on both sides, then shares renormalised | They cannot be split between children | Spread them over the children in proportion | `to_units` |
| C4 | Which data define the units | The 16S data being used and the pooled SingleM of the same system | Units must suit the community. A very different community (the external sites) gets its own cut | One global cut from all sets pooled; then units are shared across studies | `main()` in `rank_matched.py` |
| C5 | SingleM side | Profile rows truncated at genus; species rows added to their genus; Bacteria + Archaea only | Units go no deeper than genus | — | `singlem_paths` |

**On C4 for the external sets.** Cutting per set makes units differ between studies, so one model would not see the
same features everywhere. If the Granite test uses several sets together, the alternative is a single cut from all 16S
sets pooled. That needs a 16S set per community type (the 16S sets in FAIRe that come with metagenomes, R124
follow-up).

### D. The comparison metrics

- **Per sample:** each side's share in matched units; Spearman of log shares over units present on both sides;
  Bray-Curtis on matched units (the same metrics as `singlem_check.agreement`).
- **Per unit** (on both sides in ≥ 50% of pairs): Spearman across samples, pooled and within a cruise; the ratio of
  mean shares, 16S / SingleM.
- **Reference levels:**
  - SingleM vs KO pipeline, all genera: Spearman 0.79; above 0.1% share: 0.86; per genus across samples: 0.85.
  - 16S vs SingleM, genus: 0.70; rank-matched: 0.83.

## Testing with Granite (agreed 2026-12-08; to run once SingleM has finished I07N and I09N)

| # | Decision | Value |
|---|---|---|
| T1 | Profiles compared | (a) SingleM genus; (b) SingleM rank-matched units; (c) 16S genus; (d) 16S rank-matched units. All on the same paired samples and tiles. The KO pipeline is the reference where it is available |
| T2 | Samples | Bio-GO-SHIP I07N-2018 and I09N-2016: the 443 samples with 16S and a public metagenome |
| T3 | Hold-out | One cruise held out at a time (cruise is also the amplicon batch). With two cruises this is two folds, so the full 16-cruise SingleM model (R119 plan) is the main skill test, and this one is the 16S ↔ SingleM test |
| T4 | Model | As the main model: Granite 32 PCs, ridge, penalty by CV; targets as CLR shares per unit, and the NMF states rebuilt per profile type |
| T5 | Batch | A per-study (here per-cruise) offset per unit, estimated on the training side, so a constant shift between studies does not count as error. This cannot be learned from the paired samples (R124) |
| T6 | 16S → SingleM map | A per-unit log-ratio offset (copy number, primer and extraction bias, learned on the pairs) as the simple version. A learned map (16S units → SingleM units, ridge or NNLS) is the fuller one. Both are fit on one cruise and tested on the other |
| T7 | Bar | Proposed: 16S-derived predictions within 0.05 of SingleM-derived ones in median per-unit R², and the rank-matched version not worse than genus. To be set by the user |

**Update 2026-12-17 (R127-R129).** SingleM failed the R119 bar, so the Granite test was run with the KO-pipeline
targets in place of SingleM (`scripts/amplicon_granite_test.py`, R129). On I07N + I09N alone even the KO targets have
almost no held-out skill (one cruise held out: median R² −0.83; latitude blocks: 0.01), so this test bed cannot rank 16S
against KO. It does show that 16S needs the per-feature offset (T6). Uncorrected 16S used as KO training data gives
median R² −1.06 (genus, blocks); with the offset it gives −0.05, about the same as KO (0.01). The proper test is next:
the KO model of the other cruises, with I07N / I09N added as KO or as 16S + offset. The metagenome profiler for new sets
is open again (Kraken2 pilot, R130).

## Open questions

1. A global unit cut (all sets pooled) or one per set (C4)? This depends on whether models are fit across sets.
2. Should the B3 crosswalk targets be capped at family? A sensitivity run would show it (`XW_AGREE` 0.95; family cap).
3. Other primer pairs (515F/806R and others) need their own paired data. Candidates are the FAIRe studies with both
   metagenomes and amplicons: PRJEB54611 (55 samples), PRJEB22348 (45), PRJNA222777 (18).
4. The cruise shift: is it in the amplicons (two MiSeq batches) or in the metagenomes (library preparation)? The KO
   pipeline on the same metagenomes could tell, because the metagenome side is shared.
