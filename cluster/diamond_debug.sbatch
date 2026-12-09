#!/bin/bash
#SBATCH --job-name=bgs_diamond_debug
#SBATCH --partition=morrill
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Why does SingleM's diamond prefilter fail on some runs (R123/R125: 25 external runs, exit status 1, SingleM keeps no
# stderr)? Reruns the exact diamond command SingleM used on one failing read file, with diamond's own stderr kept, and
# checks the file itself.
#  1. the file: gzip integrity, read count, read-length range, characters other than ACGTN in sequence lines, records
#     whose sequence and quality lengths differ
#  2. diamond as SingleM called it (output discarded), exit status and the last 25 lines of its stderr
#  3. the lines diamond wrote into SingleM's pipe.log just before the traceback
#
#   cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#   sbatch --account=191001-364393 --export=ALL,SET=emo_bon,RUN=ERR14888978 cluster/diamond_debug.sbatch
#   (READ=1 or 2: which file; default = the one named in pipe.log's failing command)

set -euo pipefail
SM_ENV="${SM_ENV:-/scratch/morrill/users/${USER}/conda_envs/singlem}"
export BGS_CONDA_ENV="${BGS_CONDA_ENV:-/scratch/morrill/users/${USER}/conda_envs/biogoship}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
: "${SET:?set SET=<set>}"; : "${RUN:?set RUN=<run accession>}"
LOG="data/external/${SET}/singlem/${RUN}/pipe.log"
MP="$(cat "${REPO_ROOT}/data/reference/singlem/METAPACKAGE")"
if [ -z "${READ:-}" ]; then
  q="$(grep -o "'--query', '[^']*'" "${LOG}" | tail -1 | sed "s/'--query', '//; s/'\$//")"
else
  q="${REPO_ROOT}/data/external/${SET}/reads/fastq/${RUN}_${READ}.fastq.gz"
fi
echo "Job started: $(date); file ${q}"
ls -la "${q}"

echo "== 1. the file"
gzip -t "${q}" && echo "gzip -t: ok" || echo "gzip -t: FAILED"
zcat "${q}" | awk 'NR % 4 == 2 { n++; l = length($0); if (n == 1 || l < mn) mn = l; if (l > mx) mx = l; if ($0 ~ /[^ACGTN]/) bad++; s = l }
                   NR % 4 == 0 { if (length($0) != s) mism++ }
                   NR % 4 == 1 && substr($0, 1, 1) != "@" { hdr++ }
                   END { printf "reads %d; length %d-%d; sequences with characters other than ACGTN %d; seq/qual length mismatches %d; bad headers %d; lines %d\n", n, mn, mx, bad, mism, hdr, NR }'

echo "== 2. diamond as SingleM ran it"
set +u; source "${CONDA_SH}"; conda activate "${SM_ENV}"; set -u
diamond version
set +e
diamond blastx --outfmt 6 qseqid full_qseq sseqid qstart qend --max-target-seqs 1 --evalue 0.01 --frameshift 15 \
  --range-culling --range-cover 1 --threads "${SLURM_CPUS_PER_TASK:-16}" --query "${q}" \
  --db "${MP}/payload_directory/prefilter.fna.dmnd" --block-size 0.5 --target-indexed -c1 --min-orf 24 --query-gencode 4 \
  > /dev/null 2> "${TMPDIR}/diamond_${RUN}.err"
rc=$?
set -e
echo "diamond exit status ${rc}; last 25 stderr lines:"
tail -25 "${TMPDIR}/diamond_${RUN}.err"
rm -f "${TMPDIR}/diamond_${RUN}.err"

echo "== 3. pipe.log just before the traceback"
grep -v " INFO: " "${LOG}" | grep -B12 -m1 "^Traceback" || true
echo "Job finished: $(date)"
