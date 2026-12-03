#!/bin/bash
#SBATCH --job-name=bgs_sst_ostia
#SBATCH --partition=service
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# All-OSTIA control for the coverage project (CLUSTER.md X9a): copies of the Bio-GO-SHIP, FAIRe and external tiles
# whose SST channel is OSTIA + -0.142 K on every pixel (scripts/fill_sst_l4.py --ostia-only), exactly as the ocean
# reference tiles (X8, NO_SST=1 OSTIA_ONLY=1). Then both sides of the coverage comparison carry the same SST source,
# and we can measure how far SLSTR vs OSTIA texture alone moves an embedding.
# Reuses the OSTIA files already in data/sst_l4, data/faire/sst_l4 and data/external/<set>/sst_l4 (same subsets);
# downloads only what is missing. Originals and *_sst_l4 are not touched. Resumable.
# Then cluster/embed_sst_ostia.sbatch (GPU, X9b).
#
#   sbatch --account=191001-364393 cluster/sst_ostia_control.sbatch

set -euo pipefail
export BGS_CONDA_ENV="${BGS_CONDA_ENV:-/scratch/morrill/users/${USER}/conda_envs/biogoship}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"

if [ -f cdse_credentials.sh ]; then
  source cdse_credentials.sh
fi
if [ -z "${COPERNICUSMARINE_SERVICE_USERNAME:-}" ] || [ -z "${COPERNICUSMARINE_SERVICE_PASSWORD:-}" ]; then
  echo "No Copernicus Marine credentials: add them to cdse_credentials.sh (see cdse_credentials.sh.example)." >&2
  exit 1
fi
export COPERNICUSMARINE_CREDENTIALS_DIRECTORY="${REPO_ROOT}/.cache/copernicusmarine"
export COPERNICUSMARINE_CACHE_DIRECTORY="${REPO_ROOT}/.cache/copernicusmarine"
mkdir -p "${COPERNICUSMARINE_CREDENTIALS_DIRECTORY}"

echo "Job started: $(date)"
# original and FAIRe cruises: same OSTIA subsets as cluster/sst_variants.sbatch (one per section)
for set in "data/manifests data" "data/faire/manifests data/faire"; do
  read -r manifests root <<< "${set}"
  python scripts/fill_sst_l4.py --ostia-only --manifest-csv "${manifests}/biogoship_tile_manifest.csv" \
    --tiles-root "${root}/tiles" --out-root "${root}/tiles_sst_ostia" \
    --out-manifest "${manifests}/biogoship_tile_manifest_sst_ostia.csv" --log-csv "${root}/sst_ostia_log.csv" \
    --l4-dir "${root}/sst_l4"
  mkdir -p "${root}/embeddings_sst_ostia"
  python scripts/pool_tile_features.py --manifest-csv "${manifests}/biogoship_tile_manifest_sst_ostia.csv" \
    --out-csv "${root}/embeddings_sst_ostia/tile_raw_features.csv"
done
# external sets: same OSTIA subsets as cluster/external_tiles.sbatch (split at 5-day gaps)
for name in jgi_flinkstrom tara_pacific emo_bon; do
  root="data/external/${name}"
  python scripts/fill_sst_l4.py --ostia-only --manifest-csv "${root}/manifests/biogoship_tile_manifest.csv" \
    --tiles-root "${root}/tiles" --out-root "${root}/tiles_sst_ostia" \
    --out-manifest "${root}/manifests/biogoship_tile_manifest_sst_ostia.csv" --log-csv "${root}/sst_ostia_log.csv" \
    --l4-dir "${root}/sst_l4" --split-gap-days 5
  mkdir -p "${root}/embeddings_sst_ostia"
  python scripts/pool_tile_features.py --manifest-csv "${root}/manifests/biogoship_tile_manifest_sst_ostia.csv" \
    --out-csv "${root}/embeddings_sst_ostia/tile_raw_features.csv"
done
echo "Job finished: $(date)"
