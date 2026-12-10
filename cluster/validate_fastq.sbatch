#!/bin/bash
#SBATCH --job-name=bgs_validate_fastq
#SBATCH --partition=morrill
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# R125: check every downloaded read file of the given sets is valid FASTQ. 25 subsampled files (Tara Pacific 5,
# EMO BON 12, JGI 8) were not: records out of frame, so SingleM failed and the KO pipeline read only their clean start.
# Per file (in parallel): gzip integrity, records, bad records (@ header, + separator, sequence vs quality length),
# and for subsampled files (.sub) whether the record count is the one asked for.
# By default only subsampled files are checked (full files passed ENA's MD5); ALL=1 checks every file.
# FIX=1 renames each bad file to <file>.bad and removes its .ok/.sub markers, so the next download_reads.sbatch with
# the same SETS (and SUBSAMPLE_PAIRS) fetches it again; the run's SingleM folder is left for --list to pick up.
# Output: logs/fastq_check_<stamp>.tsv (set, file, status, records, bad_records) and a summary.
#
#   cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#   sbatch --account=191001-364393 --export=ALL,SETS=tara_pacific,emo_bon,jgi_flinkstrom,faire_metagenomes,FIX=1 cluster/validate_fastq.sbatch

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
SETS="${SETS:?set SETS=a,b,...}"
ALL="${ALL:-0}"; FIX="${FIX:-0}"
OUTF="${REPO_ROOT}/logs/fastq_check_$(date +%Y%m%d_%H%M%S).tsv"
echo "Job started: $(date); sets ${SETS}; all files ${ALL}; fix ${FIX}"

check_one() {
  local set="$1" f="$2" n="" st rec bad
  [ -f "${f}.sub" ] && n="$(cat "${f}.sub")"
  read -r rec bad < <(gzip -dc "${f}" 2> /dev/null | awk '
    NR % 4 == 1 && substr($0, 1, 1) != "@" {b++}
    NR % 4 == 2 {l = length($0); if ($0 ~ /[^ACGTNacgtn]/) b++}
    NR % 4 == 3 && substr($0, 1, 1) != "+" {b++}
    NR % 4 == 0 && length($0) != l {b++}
    END {printf "%d %d\n", int(NR / 4), b + 0}')
  if ! gzip -t "${f}" 2> /dev/null; then st="gzip_error"
  elif [ "${bad}" -gt 0 ]; then st="malformed"
  elif [ -n "${n}" ] && [ "${rec}" -ne "${n}" ] && [ "${rec}" -gt "${n}" ]; then st="too_many_records"
  else st="ok"; fi
  printf "%s\t%s\t%s\t%s\t%s\n" "${set}" "${f}" "${st}" "${rec}" "${bad}"
  if [ "${st}" != "ok" ] && [ "${FIX}" = "1" ]; then
    mv "${f}" "${f}.bad" && rm -f "${f}.ok" "${f}.sub"
  fi
}
export -f check_one
export FIX

for set in ${SETS//,/ }; do
  d="${REPO_ROOT}/data/external/${set}/reads/fastq"
  [ -d "${d}" ] || { echo "  ${set}: no fastq folder" >&2; continue; }
  for f in "${d}"/*.fastq.gz; do
    [ -f "${f}.ok" ] || continue
    { [ "${ALL}" = "1" ] || [ -f "${f}.sub" ]; } && printf "%s\t%s\n" "${set}" "${f}"
  done
done | xargs -P "${SLURM_CPUS_PER_TASK:-16}" -L 1 bash -c 'check_one "$0" "$1"' > "${OUTF}"

echo "== ${OUTF}"
awk -F'\t' '{n[$1"\t"$3]++} END {for (k in n) print k "\t" n[k]}' "${OUTF}" | sort
echo "== not ok:"
awk -F'\t' '$3 != "ok"' "${OUTF}" | sed "s|${REPO_ROOT}/||" | head -60
echo "Job finished: $(date)"
