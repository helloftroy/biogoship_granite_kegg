#!/bin/bash
#SBATCH --job-name=bgs_kraken2
#SBATCH --partition=morrill
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

# R130: Kraken2 + Bracken profiles (GTDB r226, cluster/setup_kraken2.sbatch) on raw paired reads, for any read set in
# the external layout (data/external/<set>/reads/{runs.csv, fastq/}). The pilot asks whether whole-read profiles carry
# the KO pipeline's Granite skill (scripts/singlem_granite_test.py --source kraken2), where SingleM did not (R127, R128).
# Per run:
#   kraken2 --paired --memory-mapping --confidence CONF --report report.txt   (per-read output discarded)
#   bracken -r READ_LEN -t 10 at genus, family, order                         (bracken_<rank>.tsv)
# Outputs: data/external/<set>/kraken2/<run>/{report.txt, bracken_genus.tsv, bracken_family.tsv, bracken_order.tsv,
#          kraken2.log, time.txt, done}
# Memory: the index is 644 GB. Each array task takes a whole node (--exclusive --mem=0); the index is read into the
# page cache once (cat > /dev/null) and every run of the task maps it (--memory-mapping), so it is loaded once per task,
# not once per run. A node with less memory than the index would thrash: the job stops if MemTotal < 1.05 x index.
# Settings: CONF (default 0.1; Kraken2's default 0 over-calls on GTDB, 0.1 is a common setting), READ_LEN (default 150,
# NovaSeq / HiSeq 4000 2x150).
#
# 1. List downloaded runs not yet profiled (login node, seconds):
#      cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#      SETS=biogoship_public bash cluster/kraken2_profile.sbatch --list
# 2. Submit, a few big nodes (each task loads the index once, then runs its share of the list):
#      sbatch --account=191001-364393 --array=0-3 --export=ALL,RUNLIST=logs/kraken2_runs_<stamp>.tsv,TASKS=4 cluster/kraken2_profile.sbatch
# 3. Status:  SETS=... bash cluster/kraken2_profile.sbatch --status
#    Bring back (small):  tar czf kraken2_<set>.tgz data/external/<set>/kraken2

set -euo pipefail
K2_ENV="${K2_ENV:-/scratch/morrill/users/${USER}/conda_envs/kraken2}"
export BGS_CONDA_ENV="${BGS_CONDA_ENV:-/scratch/morrill/users/${USER}/conda_envs/biogoship}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
SETS="${SETS:-biogoship_public}"

if [ "${1:-}" = "--list" ] || [ "${1:-}" = "--status" ]; then
  mode="${1#--}"
  stamp="$(date +%Y%m%d_%H%M%S)"
  python - "${mode}" "logs/kraken2_runs_${stamp}.tsv" ${SETS//,/ } <<'EOF'
import os
import sys
import pandas as pd
mode, out, sets = sys.argv[1], sys.argv[2], sys.argv[3:]
rows = []
for s in sets:
    runs = pd.read_csv(f"data/external/{s}/reads/runs.csv", dtype=str)
    n = {"runs": len(runs), "profiled": 0, "ready": 0, "waiting": 0}
    for _, r in runs.iterrows():
        run = r["run_accession"]
        if os.path.exists(f"data/external/{s}/kraken2/{run}/done"):
            n["profiled"] += 1
            continue
        files = [f"data/external/{s}/reads/fastq/" + u.rsplit("/", 1)[1] for u in r["fastq_ftp"].split(";")]
        r1 = [f for f in files if f.endswith("_1.fastq.gz")]
        r2 = [f for f in files if f.endswith("_2.fastq.gz")]
        if len(r1) != 1 or len(r2) != 1:
            continue
        if os.path.exists(r1[0] + ".ok") and os.path.exists(r2[0] + ".ok"):
            n["ready"] += 1
            rows.append((s, run, os.path.abspath(r1[0]), os.path.abspath(r2[0])))
        else:
            n["waiting"] += 1
    print(f"{s}: {n}")
if mode == "list":
    pd.DataFrame(rows).to_csv(out, sep="\t", header=False, index=False)
    print(f"wrote {out}: {len(rows)} runs ready to profile")
EOF
  exit 0
fi

: "${RUNLIST:?set RUNLIST=logs/kraken2_runs_<stamp>.tsv (from --list)}"
TASKS="${TASKS:-1}"
TASK="${SLURM_ARRAY_TASK_ID:-0}"
CONF="${CONF:-0.1}"
READ_LEN="${READ_LEN:-150}"
THREADS="${SLURM_CPUS_ON_NODE:-32}"
DB="$(cat "${REPO_ROOT}/data/reference/kraken2/DB")"
[ -f "${DB}/unpacked.ok" ] || { echo "database not ready: ${DB}" >&2; exit 1; }
set +u; source "${CONDA_SH}"; conda activate "${K2_ENV}"; set -u
mem_kb="$(awk '/MemTotal/ {print $2}' /proc/meminfo)"
idx_kb="$(du -sk "${DB}/hash.k2d" | cut -f1)"
echo "Job started: $(date); host $(hostname); task ${TASK} of ${TASKS}; $(kraken2 --version | head -1); threads ${THREADS}"
echo "node memory $((mem_kb / 1048576)) GB; index $((idx_kb / 1048576)) GB; confidence ${CONF}; Bracken read length ${READ_LEN}"
if [ "${mem_kb}" -lt $((idx_kb * 105 / 100)) ]; then
  echo "This node has too little memory for the index; ask for a bigger node (sinfo -o '%P %N %m')." >&2
  exit 1
fi
t0=$(date +%s)
cat "${DB}"/*.k2d > /dev/null
echo "index read into the page cache in $(( $(date +%s) - t0 )) s"

i=0
while IFS=$'\t' read -r set run r1 r2; do
  if [ $((i % TASKS)) -ne "${TASK}" ]; then i=$((i + 1)); continue; fi
  i=$((i + 1))
  out="${REPO_ROOT}/data/external/${set}/kraken2/${run}"
  [ -f "${out}/done" ] && continue
  mkdir -p "${out}"
  start=$(date +%s)
  if kraken2 --db "${DB}" --memory-mapping --threads "${THREADS}" --paired --gzip-compressed --confidence "${CONF}" \
       --report "${out}/report.txt" --output /dev/null "${r1}" "${r2}" > "${out}/kraken2.log" 2>&1; then
    mid=$(date +%s)
    ok=1
    for lv in G:genus F:family O:order; do
      bracken -d "${DB}" -i "${out}/report.txt" -o "${out}/bracken_${lv#*:}.tsv" -w "${out}/bracken_${lv#*:}_report.txt" \
        -r "${READ_LEN}" -l "${lv%%:*}" -t 10 >> "${out}/bracken.log" 2>&1 || ok=0
    done
    end=$(date +%s)
    printf "kraken2_s\t%s\nbracken_s\t%s\nconfidence\t%s\nread_len\t%s\n" $((mid - start)) $((end - mid)) "${CONF}" "${READ_LEN}" > "${out}/time.txt"
    if [ "${ok}" = 1 ]; then
      touch "${out}/done"
      echo "  ${set} ${run}: kraken2 $((mid - start)) s, bracken $((end - mid)) s; $(grep -m1 'sequences classified' "${out}/kraken2.log" | sed 's/^ *//')"
    else
      echo "  ${set} ${run}: bracken FAILED, see ${out}/bracken.log" >&2
    fi
  else
    echo "  ${set} ${run}: kraken2 FAILED, see ${out}/kraken2.log" >&2
  fi
done < "${RUNLIST}"
echo "Job finished: $(date)"
