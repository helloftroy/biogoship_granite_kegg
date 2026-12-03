#!/bin/bash
#SBATCH --job-name=bgs_embed_ostia
#SBATCH --partition=gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Granite embeddings of the all-OSTIA control tiles (CLUSTER.md X9b; after cluster/sst_ostia_control.sbatch):
#   data/embeddings_sst_ostia/, data/faire/embeddings_sst_ostia/, data/external/<set>/embeddings_sst_ostia/
#
#   sbatch --account=191001-364393 cluster/embed_sst_ostia.sbatch
#   sbatch --account=191001-364393 --dependency=afterok:<sst_ostia_control job id> cluster/embed_sst_ostia.sbatch

set -euo pipefail
export BGS_CONDA_ENV="${BGS_CONDA_ENV:-/scratch/morrill/users/${USER}/conda_envs/biogoship}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
export HF_HUB_OFFLINE=1

echo "Job started: $(date)"
for set in "data/manifests data" "data/faire/manifests data/faire"; do
  read -r manifests root <<< "${set}"
  python scripts/embed_tiles.py --local-files-only \
    --manifest-csv "${manifests}/biogoship_tile_manifest_sst_ostia.csv" --out-dir "${root}/embeddings_sst_ostia"
done
for name in jgi_flinkstrom tara_pacific emo_bon; do
  root="data/external/${name}"
  python scripts/embed_tiles.py --local-files-only --positions fixed \
    --manifest-csv "${root}/manifests/biogoship_tile_manifest_sst_ostia.csv" --out-dir "${root}/embeddings_sst_ostia"
done
echo "Job finished: $(date)"
echo "Bring back: data/embeddings_sst_ostia/, data/faire/embeddings_sst_ostia/, data/external/<set>/embeddings_sst_ostia/"
echo "  (bundle zip + tile_raw_features.csv each), data/sst_ostia_log.csv, data/faire/sst_ostia_log.csv,"
echo "  data/external/<set>/sst_ostia_log.csv"
