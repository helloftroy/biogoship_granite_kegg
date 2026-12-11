#!/bin/bash
# X16 (RESULTS.md R101 note, NOTE_external_reads_malformed.md): redo the KO pipeline for the 25 external runs whose
# subsampled FASTQ was malformed (R125), now that X15 has re-downloaded them with every record validated.
# Login node; no compute. Two modes:
#
#   bash cluster/redo_malformed.sh --aside   checks each run's new _1/_2 files have .ok markers and no .bad copy is in
#                                            use, then moves its old outputs to data/external/<set>/malformed_old/:
#                                              mapping/<run>/ (incl. work/ and the done marker)
#                                              ko_pipeline/cov0/<run>/, ko_pipeline/cov50/<run>/
#                                            and writes logs/redo_malformed_runs.tsv (the 25 lines of a map_reads --list
#                                            list), printing the sbatch lines for map, count and pack.
#   bash cluster/redo_malformed.sh --status  pairs_in of each redone run (expect ~20 M, or the run's total if smaller)
#
# Moving rather than deleting keeps the old counts for the before/after comparison in RESULTS.md.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
cd "${REPO_ROOT}"

RUNS="tara_pacific ERR11733796
tara_pacific ERR11733709
tara_pacific ERR11733637
tara_pacific ERR11733853
tara_pacific ERR12071049
emo_bon ERR14888978
emo_bon ERR14888977
emo_bon ERR13954739
emo_bon ERR14888798
emo_bon ERR14888975
emo_bon ERR14888972
emo_bon ERR14888973
emo_bon ERR14888899
emo_bon ERR13955092
emo_bon ERR14888679
emo_bon ERR13954276
emo_bon ERR14888793
jgi_flinkstrom SRR8361104
jgi_flinkstrom SRR8361102
jgi_flinkstrom SRR7054528
jgi_flinkstrom SRR8361517
jgi_flinkstrom SRR8361371
jgi_flinkstrom SRR8360548
jgi_flinkstrom SRR8360547
jgi_flinkstrom SRR7608232"
LIST=logs/redo_malformed_runs.tsv

if [ "${1:-}" = "--status" ]; then
  printf "%-15s %-12s %10s %10s %s\n" set run pairs_in after_trim done
  echo "${RUNS}" | while read -r S R; do
    f="data/external/${S}/mapping/${R}/summary.tsv"
    if [ -f "${f}" ]; then
      read -r pin ptrim < <(awk -F'\t' 'NR==2 {print $5, $6}' "${f}")
    else pin=-; ptrim=-; fi
    d=no; [ -f "data/external/${S}/mapping/${R}/done" ] && d=yes
    printf "%-15s %-12s %10s %10s %s\n" "${S}" "${R}" "${pin}" "${ptrim}" "${d}"
  done
  echo "Counting: RUNLIST=${LIST} bash cluster/count_reads.sbatch --status"
  exit 0
fi

[ "${1:-}" = "--aside" ] || { echo "usage: $0 --aside | --status" >&2; exit 2; }

# 1. every new file present and validated
bad=0
while read -r S R; do
  for m in 1 2; do
    f="data/external/${S}/reads/fastq/${R}_${m}.fastq.gz"
    if [ ! -f "${f}" ] || [ ! -f "${f}.ok" ]; then echo "NOT READY: ${f} (missing file or .ok)"; bad=1; fi
  done
done <<< "${RUNS}"
[ "${bad}" = 0 ] || { echo "Some files are not re-downloaded yet; nothing moved." >&2; exit 1; }

# 2. move old outputs aside (skip if already moved, so the script can be rerun)
while read -r S R; do
  old="data/external/${S}/malformed_old"
  mkdir -p "${old}/mapping" "${old}/ko_pipeline/cov0" "${old}/ko_pipeline/cov50"
  for p in "mapping/${R}" "ko_pipeline/cov0/${R}" "ko_pipeline/cov50/${R}"; do
    src="data/external/${S}/${p}"
    if [ -e "${src}" ] && [ ! -e "${old}/${p}" ]; then mv "${src}" "${old}/${p}"; echo "moved ${src}"
    elif [ -e "${old}/${p}" ]; then echo "already aside: ${old}/${p}"; fi
  done
done <<< "${RUNS}"

# 3. run list with only these runs, same format as map_reads.sbatch --list
out="$(SETS=tara_pacific,emo_bon,jgi_flinkstrom bash cluster/map_reads.sbatch --list | grep '^List: ' | cut -d' ' -f2)"
awk 'NR==FNR {want[$2] = 1; next} ($3 in want)' <(echo "${RUNS}") "${out}" > "${LIST}"
n="$(wc -l < "${LIST}" | tr -d ' ')"
echo "${LIST}: ${n} runs (expect 25)"
[ "${n}" = 25 ] || echo "WARNING: expected 25 runs" >&2
cat <<EOF
Next:
  sbatch --account=191001-364393 --mem=48G --array=0-24 --export=ALL,RUNLIST=${LIST} cluster/map_reads.sbatch
  (when all mapped: bash cluster/redo_malformed.sh --status)
  sbatch --account=191001-364393 --array=0-24 --export=ALL,RUNLIST=${LIST} cluster/count_reads.sbatch
  (when counted: RUNLIST=${LIST} bash cluster/count_reads.sbatch --status)
  sbatch --account=191001-364393 --export=ALL,RUNLIST=${LIST} cluster/pack_external_counts.sbatch
  then scp data/external/packs/{tara_pacific,emo_bon,jgi_flinkstrom}_counts.tar and packs/status.tsv to the Mac
EOF
