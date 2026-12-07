#!/bin/bash
#SBATCH --job-name=bgs_setup_singlem
#SBATCH --partition=service
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Marker-gene profiler for the next paper's read sets (R119): SingleM (wwood/singlem, GTDB taxonomy), run on raw reads by
# cluster/singlem_profile.sbatch. Needs the internet (bioconda, Zenodo), hence service.
# 1. Environment /scratch/morrill/users/$USER/conda_envs/singlem (bioconda singlem, latest; pigz). conda writes under
#    $HOME, which is full, so HOME points at scratch while conda runs (as setup_mapping_env.sbatch).
# 2. The default SingleM metapackage (GTDB release of the installed version) into data/reference/singlem/; its path is
#    written to data/reference/singlem/METAPACKAGE for the profiling job.
# 3. Prints versions and runs SingleM's own check on the metapackage.
#
#   cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#   sbatch --account=191001-364393 cluster/setup_singlem_env.sbatch

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
SM_ENV="${SM_ENV:-${SCRATCH_USER_DIR}/conda_envs/singlem}"
REF="${REPO_ROOT}/data/reference/singlem"
mkdir -p "${REF}"

echo "Job started: $(date)"
set +u; source "${CONDA_SH}"; set -u
if [ ! -x "${SM_ENV}/bin/singlem" ]; then
  FAKE_HOME="${SCRATCH_USER_DIR}/.home_for_conda"
  mkdir -p "${FAKE_HOME}"
  set +u
  HOME="${FAKE_HOME}" conda create -y -p "${SM_ENV}" --override-channels -c conda-forge -c bioconda singlem pigz
  set -u
fi
set +u; conda activate "${SM_ENV}"; set -u
echo "== singlem $(singlem --version 2>&1 | tail -1)"

if [ ! -s "${REF}/METAPACKAGE" ]; then
  singlem data --output-directory "${REF}"
  mp="$(find "${REF}" -maxdepth 2 -name '*.smpkg.zb' -type d | sort | tail -1)"
  [ -n "${mp}" ] || { echo "No *.smpkg.zb metapackage found under ${REF}" >&2; exit 1; }
  echo "${mp}" > "${REF}/METAPACKAGE"
fi
mp="$(cat "${REF}/METAPACKAGE")"
echo "== metapackage: ${mp}"
du -sh "${mp}"
singlem metapackage --metapackage "${mp}" --describe 2>&1 | tail -20 || true
df -h "${REPO_ROOT}" | tail -1
echo "Job finished: $(date)"
