#!/bin/bash
#SBATCH --job-name=bgs_singlem
#SBATCH --partition=morrill
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

# SingleM marker-gene profiles (GTDB taxonomy) on raw paired reads (R119), for any read set in the external layout
# (data/external/<set>/reads/{runs.csv, fastq/}). No trimming: SingleM works on raw reads.
# Per run:  singlem pipe -1 R1 -2 R2 --taxonomic-profile --otu-table   (taxon coverage per rank; OTUs per marker)
#           singlem microbial_fraction                                 (share of reads from Bacteria + Archaea)
# Outputs: data/external/<set>/singlem/<run>/{profile.tsv, otu.tsv.gz, archive.json.gz, smf.tsv, time.txt, done}
# The archive OTU table (added R123) lets `singlem renew` re-classify a run against a later metapackage without its reads.
# Check what is profiled so far:  SETS=... bash cluster/singlem_profile.sbatch --check   (scripts/singlem_check.py:
# health flags per run; genus agreement with the KO pipeline where its per-library genus reads exist on disk;
# summaries in data/results/singlem_check/)
# Needs cluster/setup_singlem_env.sbatch once, and the reads (cluster/download_reads.sbatch with the same SETS).
#
# 1. List downloaded runs not yet profiled (login node, seconds):
#      cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#      SETS=biogoship_check bash cluster/singlem_profile.sbatch --list
# 2. Pilot (the 16 R92 libraries, likely still on disk from X6), then the big set packed into TASKS array tasks:
#      sbatch --account=191001-364393 --array=0-15 --export=ALL,RUNLIST=logs/singlem_runs_<stamp>.tsv,TASKS=16 cluster/singlem_profile.sbatch
#      sbatch --account=191001-364393 --array=0-39 --export=ALL,RUNLIST=...,TASKS=40,DELETE_FASTQ=1 cluster/singlem_profile.sbatch
#    DELETE_FASTQ=1 removes a run's fastq (and .ok) after a successful profile, to keep scratch small; the reads stay on
#    ENA. Re-listing while the download is still going picks up the runs that finished since.
# 3. Status:  SETS=... bash cluster/singlem_profile.sbatch --status
#    Bring back (small):  tar cf singlem_<set>.tar data/external/<set>/singlem

set -euo pipefail
SM_ENV="${SM_ENV:-/scratch/morrill/users/${USER}/conda_envs/singlem}"
export BGS_CONDA_ENV="${BGS_CONDA_ENV:-/scratch/morrill/users/${USER}/conda_envs/biogoship}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
SETS="${SETS:-biogoship_public}"

if [ "${1:-}" = "--check" ]; then
  python scripts/singlem_check.py ${SETS//,/ }
  exit 0
fi
if [ "${1:-}" = "--list" ] || [ "${1:-}" = "--status" ]; then
  mode="${1#--}"
  stamp="$(date +%Y%m%d_%H%M%S)"
  python - "${mode}" "logs/singlem_runs_${stamp}.tsv" ${SETS//,/ } <<'EOF'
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
        if os.path.exists(f"data/external/{s}/singlem/{run}/done"):
            n["profiled"] += 1
            continue
        files = [f"data/external/{s}/reads/fastq/" + u.rsplit("/", 1)[1] for u in r["fastq_ftp"].split(";")]
        r1 = [f for f in files if f.endswith("_1.fastq.gz")]
        r2 = [f for f in files if f.endswith("_2.fastq.gz")]
        if len(r1) != 1 or len(r2) != 1:
            print(f"  {s} {run}: not a _1/_2 pair, skipped")
            continue
        if os.path.exists(r1[0] + ".ok") and os.path.exists(r2[0] + ".ok"):
            n["ready"] += 1
            rows.append((s, run, os.path.abspath(r1[0]), os.path.abspath(r2[0]), int(r["base_count"])))
        else:
            n["waiting"] += 1
    print(f"{s}: {n}")
if mode == "list":
    rows.sort(key=lambda x: x[4])
    pd.DataFrame(rows).to_csv(out, sep="\t", header=False, index=False)
    print(f"wrote {out}: {len(rows)} runs ready to profile")
EOF
  exit 0
fi

: "${RUNLIST:?set RUNLIST=logs/singlem_runs_<stamp>.tsv (from --list)}"
TASKS="${TASKS:-1}"
TASK="${SLURM_ARRAY_TASK_ID:-0}"
DELETE_FASTQ="${DELETE_FASTQ:-0}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
MP="$(cat "${REPO_ROOT}/data/reference/singlem/METAPACKAGE")"
set +u; source "${CONDA_SH}"; conda activate "${SM_ENV}"; set -u
echo "Job started: $(date); task ${TASK} of ${TASKS}; singlem $(singlem --version 2>&1 | tail -1); metapackage $(basename "${MP}")"

i=0
while IFS=$'\t' read -r set run r1 r2 bases; do
  if [ $((i % TASKS)) -ne "${TASK}" ]; then i=$((i + 1)); continue; fi
  i=$((i + 1))
  out="${REPO_ROOT}/data/external/${set}/singlem/${run}"
  [ -f "${out}/done" ] && continue
  mkdir -p "${out}"
  work="${TMPDIR}/singlem_${run}_${SLURM_JOB_ID:-local}"
  rm -rf "${work}" && mkdir -p "${work}"
  start=$(date +%s)
  if singlem pipe -1 "${r1}" -2 "${r2}" --metapackage "${MP}" --threads "${THREADS}" \
       --taxonomic-profile "${work}/profile.tsv" --otu-table "${work}/otu.tsv" --archive-otu-table "${work}/archive.json" \
       > "${out}/pipe.log" 2>&1; then
    mid=$(date +%s)
    # share of reads from Bacteria + Archaea (renamed from prokaryotic_fraction in later versions)
    (singlem microbial_fraction -1 "${r1}" -2 "${r2}" -p "${work}/profile.tsv" --metapackage "${MP}" > "${work}/smf.tsv" 2> "${out}/smf.log" \
      || singlem prokaryotic_fraction -1 "${r1}" -2 "${r2}" -p "${work}/profile.tsv" --metapackage "${MP}" > "${work}/smf.tsv" 2>> "${out}/smf.log") \
      || echo "  ${run}: microbial_fraction failed (profile kept)" >&2
    gzip -f "${work}/otu.tsv" "${work}/archive.json"
    mv "${work}/profile.tsv" "${work}/otu.tsv.gz" "${work}/archive.json.gz" "${out}/"
    [ -s "${work}/smf.tsv" ] && mv "${work}/smf.tsv" "${out}/"
    end=$(date +%s)
    printf "bases\t%s\npipe_s\t%s\nsmf_s\t%s\nthreads\t%s\n" "${bases}" $((mid - start)) $((end - mid)) "${THREADS}" > "${out}/time.txt"
    touch "${out}/done"
    echo "  ${set} ${run}: $(awk -v b="${bases}" 'BEGIN{printf "%.2f Gbp", b/1e9}'), pipe $((mid - start)) s, fraction $((end - mid)) s"
    if [ "${DELETE_FASTQ}" = "1" ]; then rm -f "${r1}" "${r1}.ok" "${r2}" "${r2}.ok"; fi
  else
    echo "  ${set} ${run}: singlem pipe FAILED, see ${out}/pipe.log" >&2
  fi
  rm -rf "${work}"
done < "${RUNLIST}"
echo "Job finished: $(date)"
