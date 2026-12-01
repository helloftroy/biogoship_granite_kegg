#!/bin/bash
#SBATCH --job-name=bgs_harmonize
#SBATCH --partition=morrill
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

# R99: make external reads look like Bio-GO-SHIP reads, then map and count them with the unchanged pipeline, to measure
# how much of the external offsets harmonization removes (RESULTS.md R98, R99). Plan: data/external/harmonize/plan.tsv
# (scripts/harmonize_plan.py, committed): 80 runs (Tara 30, EMO BON 0.2-3 um 30, JGI Monterey Bay 20) from the
# already downloaded first-20 M-pair fastqs (data/external/<set>/reads/fastq/).
# Variants (each becomes its own "set" for map_reads / count_reads / pack_external_counts):
#   harmonize_d    first n_d pairs (per run: pairs giving the Bio-GO-SHIP median of 3.42 M KO counts at this run's yield)
#   harmonize_p    first 9.67 M pairs (Bio-GO-SHIP median read pairs after trimming), reads untouched
#   harmonize_dl   as p, each pair truncated to lengths drawn from the Bio-GO-SHIP post-trim length distribution
#
# Steps (from the repo on scratch: cd /scratch/morrill/users/$USER/biogoship_granite_kegg):
#   0. git pull (plan.tsv, scripts/truncate_pairs.py, this file)
#   1. Bio-GO-SHIP post-trim lengths (first 1 M pairs of each of the 16 check libraries, our trimmomatic rule; ~30 min):
#        sbatch --account=191001-364393 --export=ALL,MODE=lengths cluster/harmonize_reads.sbatch
#      -> data/external/harmonize/bgs_trimmed_lengths.tsv (len1, len2, count), bgs_trim_stats.tsv
#      Needs data/external/biogoship_check/reads/fastq/<run>_{1,2}.fastq.gz (R92 download). If deleted, re-download:
#        sbatch --account=191001-364393 --partition=service --export=ALL,SETS=biogoship_check,SUBSAMPLE_PAIRS=2000000 cluster/download_reads.sbatch
#   2. Make the variant fastqs, one array task per plan line (after step 1; ~10-20 min per run):
#        sbatch --account=191001-364393 --array=0-79%40 cluster/harmonize_reads.sbatch
#      Needs the external raw fastqs (with .ok). If deleted, re-download them (first-N subsampling is deterministic,
#      so the same reads come back): sbatch ... --export=ALL,SETS=<set>,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch
#   3. List the variants for mapping (login node, seconds); prints the map / count / pack commands:
#        bash cluster/harmonize_reads.sbatch --list
#   4. Map, count, pack with the printed commands (map_reads / count_reads / pack_external_counts, unchanged).
# Status: bash cluster/harmonize_reads.sbatch --status
# Resumable: finished variants (.ok) are skipped.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
MAP_ENV="${MAP_ENV:-${SCRATCH_USER_DIR}/conda_envs/bgs-mapping}"
PIPE="${BGS_PIPELINE:-${SCRATCH_USER_DIR}/biogoship-metagenomics/mapping_pipeline}"
export PATH="${PATH}:${MAP_ENV}/bin"   # pigz, trimmomatic; the env's python stays first
PLAN="${REPO_ROOT}/data/external/harmonize/plan.tsv"
LEN="${REPO_ROOT}/data/external/harmonize/bgs_trimmed_lengths.tsv"
VARIANTS="${VARIANTS:-d p dl}"
MODE="${MODE:-${1:-make}}"
[ "${MODE}" = "--list" ] && MODE=list
[ "${MODE}" = "--status" ] && MODE=status

if [ "${MODE}" = "lengths" ]; then
  W="${REPO_ROOT}/data/external/harmonize/bgs_trim_work"
  mkdir -p "${W}"
  printf "run\tpairs_in\tpairs_kept\n" > "${REPO_ROOT}/data/external/harmonize/bgs_trim_stats.tsv"
  tail -n +2 "${REPO_ROOT}/data/external/biogoship_check/reads/runs.csv" | python -c "
import csv, sys
for r in csv.reader(sys.stdin):
    files = [u.rsplit('/', 1)[1] for u in r[11].split(';')]
    print(r[2], [f for f in files if f.endswith('_1.fastq.gz')][0], [f for f in files if f.endswith('_2.fastq.gz')][0])
" | while read -r RUN F1 F2; do
    R1="${REPO_ROOT}/data/external/biogoship_check/reads/fastq/${F1}"; R2="${REPO_ROOT}/data/external/biogoship_check/reads/fastq/${F2}"
    [ -f "${R1}" ] && [ -f "${R2}" ] || { echo "missing ${R1} / ${R2}: re-download (see header)" >&2; exit 2; }
    echo "$(date '+%F %T') ${RUN}"
    # head closes the stream early (SIGPIPE to pigz -dc), so the pipeline status is ignored and the line count checked
    pigz -dc "${R1}" 2>/dev/null | head -n 4000000 | pigz -1 > "${W}/in_1.fq.gz" || true
    pigz -dc "${R2}" 2>/dev/null | head -n 4000000 | pigz -1 > "${W}/in_2.fq.gz" || true
    [ "$(pigz -dc "${W}/in_1.fq.gz" | wc -l)" -eq "$(pigz -dc "${W}/in_2.fq.gz" | wc -l)" ] || { echo "${RUN}: mates differ" >&2; exit 3; }
    trimmomatic PE -threads "${SLURM_CPUS_PER_TASK:-8}" "${W}/in_1.fq.gz" "${W}/in_2.fq.gz" \
      "${W}/p_1.fq.gz" "${W}/u_1.fq.gz" "${W}/p_2.fq.gz" "${W}/u_2.fq.gz" \
      ILLUMINACLIP:"${PIPE}/resources/adapters.fa":2:30:7 LEADING:2 TRAILING:2 SLIDINGWINDOW:4:2 MINLEN:50 2> "${W}/${RUN}.trim.log"
    pin=$(grep -o "Input Read Pairs: [0-9]*" "${W}/${RUN}.trim.log" | grep -o "[0-9]*$")
    pk=$(grep -o "Both Surviving: [0-9]*" "${W}/${RUN}.trim.log" | grep -o "[0-9]*$")
    printf "%s\t%s\t%s\n" "${RUN}" "${pin}" "${pk}" >> "${REPO_ROOT}/data/external/harmonize/bgs_trim_stats.tsv"
    paste <(pigz -dc "${W}/p_1.fq.gz" | awk 'NR % 4 == 2 { print length($0) }') \
          <(pigz -dc "${W}/p_2.fq.gz" | awk 'NR % 4 == 2 { print length($0) }') >> "${W}/pairs_lengths.txt"
  done
  awk -F'\t' 'BEGIN { print "len1\tlen2\tcount" } { n[$1 "\t" $2]++ } END { for (k in n) print k "\t" n[k] }' "${W}/pairs_lengths.txt" > "${LEN}"
  awk -F'\t' 'NR > 1 { s1 += $1 * $3; s2 += $2 * $3; c += $3 } END { printf "pairs %d; mean length R1 %.1f, R2 %.1f\n", c, s1 / c, s2 / c }' "${LEN}"
  cat "${REPO_ROOT}/data/external/harmonize/bgs_trim_stats.tsv"
  rm -rf "${W}"
  exit 0
fi

if [ "${MODE}" = "list" ] || [ "${MODE}" = "status" ]; then
  stamp="$(date +%Y%m%d_%H%M%S)"
  for v in ${VARIANTS}; do
    list="logs/harmonize_runs_${v}_${stamp}.tsv"
    : > "${list}"
    n=0; made=0; mapped=0; counted=0
    while IFS=$'\t' read -r SET SAMPLE RUN R1 R2 ND NP KPP; do
      [ "${SET}" = "set" ] && continue
      n=$((n + 1))
      d="data/external/harmonize_${v}/reads/fastq"
      [ -f "${d}/${RUN}_1.fastq.gz.ok" ] || continue
      made=$((made + 1))
      np=$([ "${v}" = d ] && echo "${ND}" || echo "${NP}")
      printf "harmonize_%s\t%s\t%s\t%s\t%s\t%s\n" "${v}" "${SAMPLE}" "${RUN}" "$(pwd)/${d}/${RUN}_1.fastq.gz" "$(pwd)/${d}/${RUN}_2.fastq.gz" "$((np * 300))" >> "${list}"
      [ -f "data/external/harmonize_${v}/mapping/${RUN}/done" ] && mapped=$((mapped + 1))
      [ -f "data/external/harmonize_${v}/ko_pipeline/cov50/${RUN}/taxa.ok" ] && counted=$((counted + 1))
    done < "${PLAN}"
    echo "harmonize_${v}: plan ${n}, fastqs made ${made}, mapped ${mapped}, counted ${counted}"
    if [ "${MODE}" = "list" ] && [ "${made}" -gt 0 ]; then
      sort -t$'\t' -k6,6n "${list}" -o "${list}"
      echo "  list: ${list}"
      echo "  map:   sbatch --account=191001-364393 --mem=48G --array=0-$((made - 1)) --export=ALL,RUNLIST=${list} cluster/map_reads.sbatch"
      echo "  count: sbatch --account=191001-364393 --array=0-$((made - 1))%20 --export=ALL,RUNLIST=${list} cluster/count_reads.sbatch"
      echo "  pack:  sbatch --account=191001-364393 --export=ALL,RUNLIST=${list} cluster/pack_external_counts.sbatch"
    else
      rm -f "${list}"
    fi
  done
  exit 0
fi

# make: one plan line per array task
[ -f "${LEN}" ] || { echo "Missing ${LEN}: run MODE=lengths first" >&2; exit 2; }
line="$(tail -n +2 "${PLAN}" | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p")"
[ -n "${line}" ] || { echo "No plan line $((SLURM_ARRAY_TASK_ID + 1))" >&2; exit 2; }
IFS=$'\t' read -r SET SAMPLE RUN R1 R2 ND NP KPP <<< "${line}"
for f in "${R1}" "${R2}"; do
  [ -f "${REPO_ROOT}/${f}.ok" ] || { echo "Missing ${f} (.ok): re-download ${SET} (see header)" >&2; exit 2; }
done
for v in ${VARIANTS}; do
  d="${REPO_ROOT}/data/external/harmonize_${v}/reads/fastq"
  mkdir -p "${d}"
  if [ -f "${d}/${RUN}_1.fastq.gz.ok" ]; then echo "${RUN} ${v}: done"; continue; fi
  case "${v}" in
    d) args=("${ND}") ;;
    p) args=("${NP}") ;;
    dl) args=("${NP}" --lengths "${LEN}" --seed "$(( 10#${RUN//[!0-9]/} % 1000000 ))") ;;
  esac
  echo "$(date '+%F %T') ${RUN} ${v}: ${args[*]}"
  python "${REPO_ROOT}/scripts/truncate_pairs.py" "${REPO_ROOT}/${R1}" "${REPO_ROOT}/${R2}" "${d}/${RUN}_1.fastq.gz" "${d}/${RUN}_2.fastq.gz" "${args[@]}"
  touch "${d}/${RUN}_1.fastq.gz.ok" "${d}/${RUN}_2.fastq.gz.ok"
done
