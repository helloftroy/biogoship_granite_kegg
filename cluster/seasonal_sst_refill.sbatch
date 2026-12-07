#!/bin/bash
#SBATCH --job-name=bgs_seasonal_refill
#SBATCH --partition=service
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# X10 repair (R117): the final SST fill of the rounds 2-3 job reused OSTIA files of the round-1 fill whose run numbers
# now meant other date ranges, so 2,883 new tiles were written with an empty SST channel (and 2,769 round-1 tiles got
# "none" in the manifest, while their files are fine). scripts/fill_sst_l4.py now names OSTIA files by date range and
# box. This job:
#   1. deletes the tiles under tiles_sst_l4/ whose file has no SST pixel (sst_valid_fraction stored in the npz = 0);
#      tiles with SST are kept and not rewritten;
#   2. reruns the all-OSTIA fill (no --overwrite: only the deleted tiles are written; OSTIA is downloaded again under
#      the new names) and the band means.
# Then embed again:
#   jid=$(sbatch --parsable --account=191001-364393 cluster/seasonal_sst_refill.sbatch)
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
echo "Job started: $(date)"
python - "${root}/tiles_sst_l4" <<'EOF'
import sys
from pathlib import Path
import numpy as np
n = gone = 0
for f in Path(sys.argv[1]).rglob("*.npz"):
    n += 1
    with np.load(f, allow_pickle=False) as z:
        empty = float(z["sst_valid_fraction"]) <= 0
    if empty:
        f.unlink()
        gone += 1
print(f"tiles_sst_l4: {n:,} files, deleted {gone:,} with no SST pixel")
EOF

python scripts/fill_sst_l4.py --manifest-csv "${dir}/biogoship_tile_manifest.csv" \
  --tiles-root "${root}/tiles" --out-root "${root}/tiles_sst_l4" \
  --out-manifest "${dir}/biogoship_tile_manifest_sst_l4.csv" --log-csv "${root}/sst_l4_log.csv" \
  --l4-dir "${root}/sst_l4" --split-gap-days 5 --ostia-only
mkdir -p "${root}/embeddings_sst_l4"
python scripts/pool_tile_features.py --manifest-csv "${dir}/biogoship_tile_manifest_sst_l4.csv" \
  --out-csv "${root}/embeddings_sst_l4/tile_raw_features.csv"
df -h "${REPO_ROOT}" | tail -1
echo "Job finished: $(date)"
