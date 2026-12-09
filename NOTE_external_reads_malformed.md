# Note for the paper (Bio-GO-SHIP) agent: 25 external read files were malformed

Written 2026-12-09 by the coverage-project agent. Details and run-level numbers are in RESULTS.md R125 ("Diamond, cause
found"). Treat this as a to-do for the current paper's external-dataset results.

## What happened

`cluster/download_reads.sbatch` with `SUBSAMPLE_PAIRS=20000000` kept the first 20 M read pairs of each external run. Its
check counted lines, not FASTQ records. 25 of the subsampled files were not valid FASTQ: records out of frame, sequence
and quality of different lengths, and one 10.6 M-character line. The KO pipeline (trimmomatic → minimap2 → counting)
stopped reading each of them at the first bad record without an error. So for these runs, the KO counts behind the
external-set results come from only the clean start of the file.

They were found because SingleM's diamond failed on exactly these 25 files, and the KO pipeline's `pairs_in`
(`data/external/<set>/mapping/<run>/summary.tsv`) falls short for exactly these runs and no others. Full-size downloads
(MD5-checked against ENA, e.g. the Bio-GO-SHIP libraries) are not affected.

## Affected runs (pairs the KO pipeline read / expected 20 M)

| Set | Run | Fraction read |
|---|---|---|
| Tara Pacific | ERR11733796 | 0.493 |
| Tara Pacific | ERR11733709 | 0.498 |
| Tara Pacific | ERR11733637 | 0.399 |
| Tara Pacific | ERR11733853 | 0.547 |
| Tara Pacific | ERR12071049 | 0.378 |
| EMO BON | ERR14888978 | 0.853 |
| EMO BON | ERR14888977 | 0.660 |
| EMO BON | ERR13954739 | 0.735 |
| EMO BON | ERR14888798 | 0.806 |
| EMO BON | ERR14888975 | 0.069 |
| EMO BON | ERR14888972 | 0.882 |
| EMO BON | ERR14888973 | 0.745 |
| EMO BON | ERR14888899 | 0.480 |
| EMO BON | ERR13955092 | 0.137 |
| EMO BON | ERR14888679 | 0.975 |
| EMO BON | ERR13954276 | 0.005 (103,000 pairs) |
| EMO BON | ERR14888793 | 0.360 |
| JGI | SRR8361104 | 0.600 |
| JGI | SRR8361102 | 0.078 |
| JGI | SRR7054528 | 0.038 (765,000 pairs) |
| JGI | SRR8361517 | 0.530 |
| JGI | SRR8361371 | 0.706 |
| JGI | SRR8360548 | 0.230 |
| JGI | SRR8360547 | 0.825 |
| JGI | SRR7608232 | 0.552 |

**What enters the paper's external targets** (`data/external/targets/<set>_samples.csv`):
- Tara Pacific, 4 of 81 samples: TARA_SAMEA6010399, TARA_SAMEA6021921, TARA_SAMEA6036575, TARA_SAMEA6043581.
- EMO BON, 10 of 122: EMOBON_AAOT_Wa_46, EMOBON_EMT21_Wa_32, EMOBON_IUIEilat_Wa_12, EMOBON_RFormosa_Wa_12, _15, _21,
  _25, _26, EMOBON_ROSKOGO_Wa_27, EMOBON_VB_Wa_42.
- JGI, 8 of 88: JGI_3300021341, JGI_3300024291, JGI_3300028126, JGI_3300028127, JGI_3300028136, JGI_3300028396,
  JGI_3300028414, JGI_3300028418.

**Depth-harmonization test** (R99, `data/external/harmonize/plan.tsv`, CLUSTER.md X7): 6 of its 80 runs are affected
(ERR11733637, ERR11733796, ERR14888679, ERR14888973, SRR8360548, SRR8361104). Their "as sequenced" and cut versions were
made from the malformed files.

**Expected effect.** The start of a file is a random subset of its reads, so composition should be unbiased, only
noisier. That matters mostly for the five runs with < 15% read (ERR13954276, SRR7054528, ERR14888975, SRR8361102,
ERR13955092). Run-level depth (pairs, KO counts) is wrong for all 25. That feeds the depth covariates and the R99/R103
yield comparisons.

## What to do

The coverage project is re-downloading these files with a record-level check (CLUSTER.md X15:
`validate_fastq.sbatch FIX=1` sets the bad files aside as `.bad`; `download_reads.sbatch` with
`SUBSAMPLE_PAIRS=20000000` fetches them again, and every record is now validated). Use those new files once X15 is done.
Ask the user whether X15 has finished.

1. **Re-map and re-count the 25 runs** (CLUSTER.md X3 → X4 → X5). `map_reads.sbatch` and `count_reads.sbatch` skip
   runs with a `done` marker. So first move aside, for each affected run:
   - `data/external/<set>/mapping/<run>/`;
   - its counting outputs (`data/external/<set>/ko_pipeline/cov0/<run>/` and `cov50/<run>/`);
   - the `<run>` working folder.

   Then `bash cluster/map_reads.sbatch --list` and submit; then `count_reads.sbatch`; then `pack_external_counts.sbatch`;
   bring the packs to the Mac as before.
2. **Check** that each new `summary.tsv` has `pairs_in` equal to min(read pairs, 20 M) minus trimming losses, i.e.
   close to the other runs of the set.
3. **Rebuild what depends on the external KO counts.**
   - External targets (`scripts/external_targets.py`).
   - The joint NMF: delete `data/results/joint_nmf/genus_reads_rows.pkl` first; it is a cache.
   - The few-shot, offset and state analyses (R93-R95, R103, R105; Figure 4 via `scripts/joint_states_figure.py`;
     PAPER_FIGURES.md lists the scripts per figure).
   - Report which numbers moved, in RESULTS.md, with exact values (both versions).
4. **Depth-harmonization test (R99, X7).** Redo the 6 affected runs from the new files, or drop them and state it.
5. **Optional cross-check** after step 1: the coverage project's SingleM profiles of the same 25 runs (re-profiled from
   the new files). `scripts/singlem_check.py <set>` reports agreement with the KO genus reads.

The coverage project (COVERAGE_PROJECT.md) does not depend on these KO counts any more; it uses SingleM.
