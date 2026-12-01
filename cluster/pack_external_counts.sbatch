#!/bin/bash
#SBATCH --job-name=bgs_pack_counts
#SBATCH --partition=morrill
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# Pack the external sets' counting outputs for the Mac (RESULTS.md R90): per run, the KO counts per taxon and the taxon
# abundances at every level, for coverage 0 and 50, plus the mapping summary. OG and Pfam tables are left on scratch.
# Files are already gzipped, so the archives are plain tar.
#   data/external/packs/<set>_counts.tar     ko_pipeline/cov{0,50}/<run>/level_*_{ko_counts,abundance}.tsv.gz
#                                            mapping/<run>/summary.tsv
#   data/external/packs/status.tsv           per run: set, run, mapped, counted (cov0 and cov50), files packed
# Usage: sbatch --account=191001-364393 --export=ALL,RUNLIST=logs/map_runs_<stamp>.tsv cluster/pack_external_counts.sbatch
# Then on the Mac: scp <user>@<morrill>:<repo>/data/external/packs/*.tar ~/Downloads/   (sizes are printed in the log)

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
RUNLIST="${RUNLIST:?Set RUNLIST to the list from: bash cluster/map_reads.sbatch --list}"
cd "${REPO_ROOT}/data/external"
mkdir -p packs
status=packs/status.tsv
printf "set\trun\tmapped\tcounted_cov0\tcounted_cov50\n" > "${status}"
for set in $(cut -f1 "${REPO_ROOT}/${RUNLIST}" | sort -u); do
  list="packs/${set}_files.txt"
  : > "${list}"
  while IFS=$'\t' read -r S SAMPLE RUN R1 R2 BASES; do
    [ "${S}" = "${set}" ] || continue
    m=0; c0=0; c50=0
    [ -f "${set}/mapping/${RUN}/done" ] && m=1 && echo "${set}/mapping/${RUN}/summary.tsv" >> "${list}"
    for t in 0 50; do
      d="${set}/ko_pipeline/cov${t}/${RUN}"
      if [ -f "${d}/annotations.ok" ] && [ -f "${d}/taxa.ok" ]; then
        [ "${t}" = 0 ] && c0=1 || c50=1
        ls "${d}"/level_*_ko_counts.tsv.gz "${d}"/level_*_abundance.tsv.gz >> "${list}"
      fi
    done
    printf "%s\t%s\t%s\t%s\t%s\n" "${set}" "${RUN}" "${m}" "${c0}" "${c50}" >> "${status}"
  done < "${REPO_ROOT}/${RUNLIST}"
  echo "$(date '+%F %T') ${set}: $(wc -l < "${list}") files, $(cat "${list}" | xargs du -ch 2>/dev/null | tail -1 | cut -f1)"
  tar -cf "packs/${set}_counts.tar" -T "${list}"
  echo "$(date '+%F %T') ${set}: packs/${set}_counts.tar $(du -h "packs/${set}_counts.tar" | cut -f1)"
done
cp "${status}" packs/status_copy.tsv
echo "per set: runs, mapped, counted cov0, counted cov50"
awk -F'\t' 'NR > 1 { n[$1]++; m[$1] += $3; a[$1] += $4; b[$1] += $5 } END { for (s in n) printf "%-16s %4d %4d %4d %4d\n", s, n[s], m[s], a[s], b[s] }' "${status}"
ls -lh packs/
