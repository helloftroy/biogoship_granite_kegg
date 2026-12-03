#!/bin/bash
#SBATCH --job-name=bgs_seasonal_tiles
#SBATCH --partition=service
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Seasonal, cloud-free reference draw (CLUSTER.md X10; points from scripts/build_seasonal_reference.py, in git):
#   1. rank_seasonal_days.py        candidate overpasses per anchor, 2019-2024, ranked by the EFR brightCover proxy
#   2. rounds (up to MAX_TRIES + 1): plan_seasonal_round.py -> search_seasonal_products.py -> download_tiles.py
#      -> build_tile_manifest.py; round k retries only the (anchor, season) pairs with < MIN_CLEAR clear points,
#      on the next-clearest overpass >= 10 days away. Stops when nothing is left to plan or pending.
#   3. all-OSTIA SST fill (as X8: no SLSTR download) and band means.
# Then cluster/external_embed.sbatch with SETS=seasonal_reference (GPU). Resumable at every step: re-submit after a stop.
#
#   cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#   sbatch --account=191001-364393 cluster/seasonal_tiles.sbatch
#   sbatch --account=191001-364393 --export=ALL,MAX_TRIES=2 cluster/seasonal_tiles.sbatch
#
# Overrides: MAX_TRIES=3 MIN_CLEAR=6 (of 12 points) MIN_VALID=0.8 MAX_OFFSET_KM=20

set -euo pipefail
export BGS_CONDA_ENV="${BGS_CONDA_ENV:-/scratch/morrill/users/${USER}/conda_envs/biogoship}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"

if [ -f cdse_credentials.sh ]; then
  source cdse_credentials.sh
fi
if [ -z "${CDSE_ACCESS_TOKEN:-}" ] && { [ -z "${CDSE_USERNAME:-}" ] || [ -z "${CDSE_PASSWORD:-}" ]; }; then
  echo "No CDSE credentials: create cdse_credentials.sh from cdse_credentials.sh.example." >&2
  exit 1
fi
if [ -z "${COPERNICUSMARINE_SERVICE_USERNAME:-}" ] || [ -z "${COPERNICUSMARINE_SERVICE_PASSWORD:-}" ]; then
  echo "No Copernicus Marine credentials (needed for OSTIA): add them to cdse_credentials.sh." >&2
  exit 1
fi
export CDSE_TOKEN_METHOD="${CDSE_TOKEN_METHOD:-curl}"
export CDSE_TOKEN_TIMEOUT="${CDSE_TOKEN_TIMEOUT:-600}"
export CDSE_CONNECT_TIMEOUT="${CDSE_CONNECT_TIMEOUT:-300}"
export COPERNICUSMARINE_CREDENTIALS_DIRECTORY="${REPO_ROOT}/.cache/copernicusmarine"
export COPERNICUSMARINE_CACHE_DIRECTORY="${REPO_ROOT}/.cache/copernicusmarine"
mkdir -p "${COPERNICUSMARINE_CREDENTIALS_DIRECTORY}"

root="data/external/seasonal_reference"
dir="${root}/manifests"
MAX_TRIES="${MAX_TRIES:-3}"
if [ ! -f "${root}/points.csv" ]; then
  echo "Missing ${root}/points.csv: git pull." >&2
  exit 1
fi
echo "Job started: $(date); MAX_TRIES=${MAX_TRIES} MIN_CLEAR=${MIN_CLEAR:-6}; SLSTR download: off; fill: all-OSTIA"

echo; echo "===== 1. candidate overpasses: $(date)"
python scripts/rank_seasonal_days.py --workers 3 --pause 1

for round in $(seq 1 $((MAX_TRIES + 2))); do
  echo; echo "===== 2. round ${round}: $(date)"
  python scripts/plan_seasonal_round.py --max-tries "${MAX_TRIES}" --min-clear "${MIN_CLEAR:-6}"
  read -r planned pending < "${dir}/last_planned.txt"
  if [ "${planned}" = "0" ] && [ "${pending}" = "0" ]; then
    echo "Nothing planned or pending: done with the rounds."
    break
  fi
  python scripts/search_seasonal_products.py --pause 1
  python scripts/download_tiles.py --manifest-dir "${dir}" --data-dir "${root}" --products-dir data/products \
    --positions fixed --min-valid "${MIN_VALID:-0.8}" --max-offset-km "${MAX_OFFSET_KM:-20}" \
    --download-mode files --connections 4 --no-sst
  python scripts/build_tile_manifest.py --manifest-dir "${dir}" --tile-log "${root}/tile_log.csv" \
    --out-csv "${dir}/biogoship_tile_manifest.csv"
done
echo; echo "===== final state: $(date)"
python scripts/plan_seasonal_round.py --max-tries "${MAX_TRIES}" --min-clear "${MIN_CLEAR:-6}" --report

echo; echo "===== 3. all-OSTIA SST fill: $(date)"
python scripts/fill_sst_l4.py --manifest-csv "${dir}/biogoship_tile_manifest.csv" \
  --tiles-root "${root}/tiles" --out-root "${root}/tiles_sst_l4" \
  --out-manifest "${dir}/biogoship_tile_manifest_sst_l4.csv" --log-csv "${root}/sst_l4_log.csv" \
  --l4-dir "${root}/sst_l4" --split-gap-days 5 --ostia-only --overwrite
mkdir -p "${root}/embeddings_sst_l4"
python scripts/pool_tile_features.py --manifest-csv "${dir}/biogoship_tile_manifest_sst_l4.csv" \
  --out-csv "${root}/embeddings_sst_l4/tile_raw_features.csv"
df -h "${REPO_ROOT}" | tail -1
echo "Job finished: $(date)"
echo "Next: sbatch --account=191001-364393 --export=ALL,SETS=seasonal_reference cluster/external_embed.sbatch"
