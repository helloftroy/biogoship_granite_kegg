#!/bin/bash
#SBATCH --job-name=bgs_setup_kraken2
#SBATCH --partition=service
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# R130: whole-read profiler pilot after SingleM failed the R119 bar (R127, R128). Kraken2 + Bracken on the prebuilt
# GTDB r226 database (Langmead index zone, "Latest: October 2026 update" table: k2_gtdb_genome_reps_20250609, bacterial
# and archaeal species representatives, built 2025-06-09; archive 500.9 GB, index 644.0 GB; Bracken files for 50-300-mers).
# Needs the internet (bioconda, S3), hence service.
# 1. Environment /scratch/morrill/users/$USER/conda_envs/kraken2 (bioconda kraken2, bracken, pigz); HOME on scratch
#    while conda runs (as setup_singlem_env.sbatch).
# 2. The archive into data/reference/kraken2/, resumable (curl -C -; re-submit after a 48 h stop), then unpacked to
#    data/reference/kraken2/gtdb_r226/, checked against the published MD5 list, and the archive deleted once the check
#    passes. The database path goes to data/reference/kraken2/DB for cluster/kraken2_profile.sbatch.
# 3. Prints node memory per partition (sinfo): Kraken2 holds the 644 GB index in RAM (or in the page cache with
#    --memory-mapping), so the profiling job needs a node with well over 650 GB.
# Disk: ~1.15 TB at the peak (archive + unpacked), 644 GB after.
#
#   cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#   sbatch --account=191001-364393 cluster/setup_kraken2.sbatch

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
K2_ENV="${K2_ENV:-${SCRATCH_USER_DIR}/conda_envs/kraken2}"
REF="${REPO_ROOT}/data/reference/kraken2"
NAME="k2_gtdb_genome_reps_20250609"
URL="https://genome-idx.s3.amazonaws.com/kraken/${NAME}.tar.gz"
MD5_URL="https://genome-idx.s3.amazonaws.com/kraken/gtdb_genome_reps_20250609/gtdb_genome_reps.md5"
DB="${REF}/gtdb_r226"
mkdir -p "${REF}" "${DB}"
echo "Job started: $(date)"
echo "== node memory per partition (MB) and CPUs:"
sinfo -h -o "%P %D nodes, mem %m MB, cpus %c" | sort -u || true
df -h "${REPO_ROOT}" | tail -1

set +u; source "${CONDA_SH}"; set -u
if [ ! -x "${K2_ENV}/bin/kraken2" ] || [ ! -x "${K2_ENV}/bin/bracken" ]; then
  FAKE_HOME="${SCRATCH_USER_DIR}/.home_for_conda"
  mkdir -p "${FAKE_HOME}"
  set +u
  HOME="${FAKE_HOME}" conda create -y -p "${K2_ENV}" --override-channels -c conda-forge -c bioconda kraken2 bracken pigz
  set -u
fi
set +u; conda activate "${K2_ENV}"; set -u
echo "== $(kraken2 --version | head -1); bracken $(bracken -v 2>&1 | tail -1 || true)"

if [ ! -f "${DB}/unpacked.ok" ]; then
  arch="${REF}/${NAME}.tar.gz"
  if [ ! -f "${arch}.ok" ]; then
    size="$(curl -sSIL "${URL}" | tr -d '\r' | awk 'tolower($1) == "content-length:" {n = $2} END {print n + 0}')"
    echo "== downloading ${URL} (${size} bytes)"
    tries=0
    until [ -f "${arch}" ] && [ "$(stat -c %s "${arch}")" -ge "${size}" ] && [ "${size}" -gt 0 ]; do
      tries=$((tries + 1))
      [ "${tries}" -gt 200 ] && { echo "giving up after 200 attempts" >&2; exit 1; }
      curl -fsS -L --retry 5 --retry-delay 60 --connect-timeout 60 --speed-limit 100000 --speed-time 600 \
        -C - -o "${arch}" "${URL}" || { echo "  curl stopped at $(stat -c %s "${arch}" 2> /dev/null || echo 0) bytes; retrying in 60 s" >&2; sleep 60; }
    done
    gzip -t "${arch}" && touch "${arch}.ok"
    echo "== archive complete and gzip-valid: $(date)"
  fi
  echo "== unpacking into ${DB}"
  tar -xzf "${arch}" -C "${DB}" --no-same-owner
  # the archive may hold a top folder; bring the database files up to ${DB}
  sub="$(find "${DB}" -mindepth 2 -name hash.k2d -printf '%h\n' | head -1)"
  [ -n "${sub}" ] && mv "${sub}"/* "${DB}/" && rmdir "${sub}" || true
  # the published list may name the unpacked files or the archive; check whichever it names
  curl -fsS -L -o "${DB}/published.md5" "${MD5_URL}"
  echo "== published MD5 list:"; cat "${DB}/published.md5"
  if grep -q "tar.gz" "${DB}/published.md5"; then
    want="$(grep "tar.gz" "${DB}/published.md5" | awk '{print $1}' | head -1)"
    got="$(md5sum "${arch}" | awk '{print $1}')"
    [ "${want}" = "${got}" ] && echo "archive: OK" > "${DB}/md5_check.txt" || echo "archive: FAILED (${got})" > "${DB}/md5_check.txt"
  else
    ( cd "${DB}" && md5sum -c published.md5 2>&1 ) | tee "${DB}/md5_check.txt" || true
  fi
  cat "${DB}/md5_check.txt"
  if grep -q -v ": OK$" "${DB}/md5_check.txt"; then
    echo "MD5 check failed; archive kept" >&2
    exit 1
  fi
  touch "${DB}/unpacked.ok"
  rm -f "${arch}" "${arch}.ok"
fi
echo "${DB}" > "${REF}/DB"
echo "== database ${DB}:"
ls -la "${DB}"
du -sh "${DB}"
ls "${DB}"/database*mers.kmer_distrib 2> /dev/null | xargs -n1 basename
df -h "${REPO_ROOT}" | tail -1
echo "Job finished: $(date)"
