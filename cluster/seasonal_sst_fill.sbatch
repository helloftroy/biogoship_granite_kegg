#!/bin/bash
#SBATCH --job-name=bgs_seasonal_fill
#SBATCH --partition=service
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# X10, embed what is there now while cluster/seasonal_tiles.sbatch keeps downloading (CLUSTER.md X10):
# all-OSTIA SST fill and band means for the tiles in a frozen copy of the current tile manifest (step 3 of
# seasonal_tiles.sbatch on a snapshot). The tiles job rewrites biogoship_tile_manifest.csv at the end of each round,
# hence the copy. Its own final step later fills only tiles not filled here (no --overwrite) and rewrites the
# sst_l4 manifest for all tiles. Then embed:
#
#   jid=$(sbatch --parsable --account=191001-364393 cluster/seasonal_sst_fill.sbatch)
#   sbatch --account=191001-364393 --dependency=afterok:${jid} --export=ALL,SETS=seasonal_reference cluster/external_embed.sbatch

set -euo pipefail
export BGS_CONDA_ENV="${BGS_CONDA_ENV:-/scratch/morrill/users/${USER}/conda_envs/biogoship}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
if [ -f cdse_credentials.sh ]; then
  source cdse_credentials.sh
fi
if [ -z "${COPERNICUSMARINE_SERVICE_USERNAME:-}" ] || [ -z "${COPERNICUSMARINE_SERVICE_PASSWORD:-}" ]; then
  echo "No Copernicus Marine credentials (needed for OSTIA): add them to cdse_credentials.sh." >&2
  exit 1
fi
export COPERNICUSMARINE_CREDENTIALS_DIRECTORY="${REPO_ROOT}/.cache/copernicusmarine"
export COPERNICUSMARINE_CACHE_DIRECTORY="${REPO_ROOT}/.cache/copernicusmarine"
mkdir -p "${COPERNICUSMARINE_CREDENTIALS_DIRECTORY}"

root="data/external/seasonal_reference"
dir="${root}/manifests"
snap="${dir}/biogoship_tile_manifest_snapshot.csv"
cp "${dir}/biogoship_tile_manifest.csv" "${snap}.tmp" && mv "${snap}.tmp" "${snap}"
echo "Job started: $(date); snapshot of $(($(wc -l < "${snap}") - 1)) manifest rows"

python scripts/fill_sst_l4.py --manifest-csv "${snap}" \
  --tiles-root "${root}/tiles" --out-root "${root}/tiles_sst_l4" \
  --out-manifest "${dir}/biogoship_tile_manifest_sst_l4.csv" --log-csv "${root}/sst_l4_log.csv" \
  --l4-dir "${root}/sst_l4" --split-gap-days 5 --ostia-only
mkdir -p "${root}/embeddings_sst_l4"
python scripts/pool_tile_features.py --manifest-csv "${dir}/biogoship_tile_manifest_sst_l4.csv" \
  --out-csv "${root}/embeddings_sst_l4/tile_raw_features.csv"
df -h "${REPO_ROOT}" | tail -1
echo "Job finished: $(date)"
