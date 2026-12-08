#!/bin/bash
#SBATCH --job-name=bgs_16s
#SBATCH --partition=morrill
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# 16S rRNA amplicons -> ASVs -> GTDB genera (R123), for the harmonization test: Bio-GO-SHIP's own 16S runs
# (data/external/biogoship_16s, MiSeq 2x300) against SingleM profiles of the same samples' metagenomes.
#
# Steps (helpers in scripts/amplicon_16s.py):
#  1. primers: which known pair the reads start with (515F-Y/926R, 515F/806R, ...), from the reads themselves
#  2. per run: cutadapt (forward primer required at the start of R1, reverse at the start of R2, the opposite primer
#     trimmed where a read runs through it; pairs without both primers dropped), vsearch merge (overlap >= 20,
#     <= 10 mismatches), quality filter (expected errors <= 1, length >= 200), reads relabelled by run
#  3. pooled: dereplicate (sequences seen >= 2 times), UNOISE3 (vsearch --cluster_unoise, minsize 8), de novo chimera
#     removal (uchime3) -> ASVs; every filtered read mapped back at 97 % identity -> ASV table
#  4. SINTAX: GTDB SSU (same GTDB release as SingleM where available) for names; SILVA 138.2 for chloroplast,
#     mitochondria and 18S, which are removed and counted
#  5. tables: genus shares per run, reads kept per step, summary
# Outputs: data/external/<set>/amplicon/{primers.tsv, asvs.fa, asv_table.tsv.gz, asv_taxonomy.tsv, genus_shares.csv.gz,
#          read_steps.tsv, summary.txt}. Small: bring back with  tar cf amplicon_<set>.tar data/external/<set>/amplicon
#
#   cd /scratch/morrill/users/$USER/biogoship_granite_kegg
#   sbatch --account=191001-364393 --partition=service --export=ALL,MODE=setup cluster/amplicon_16s.sbatch   # once: env + databases (internet)
#   sbatch --account=191001-364393 --export=ALL,SET=biogoship_16s cluster/amplicon_16s.sbatch
#   (FWD=... REV=... override the primer detection.)

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/cluster/env.sh"
AMP_ENV="${AMP_ENV:-${SCRATCH_USER_DIR}/conda_envs/amplicon}"
REF="${REPO_ROOT}/data/reference/amplicon"
MODE="${MODE:-run}"
SET="${SET:-biogoship_16s}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
echo "Job started: $(date); mode ${MODE}"
set +u; source "${CONDA_SH}"; set -u

if [ "${MODE}" = "setup" ]; then
  mkdir -p "${REF}"
  if [ ! -x "${AMP_ENV}/bin/vsearch" ]; then
    FAKE_HOME="${SCRATCH_USER_DIR}/.home_for_conda"; mkdir -p "${FAKE_HOME}"
    set +u; HOME="${FAKE_HOME}" conda create -y -p "${AMP_ENV}" --override-channels -c conda-forge -c bioconda cutadapt vsearch pandas pigz; set -u
  fi
  set +u; conda activate "${AMP_ENV}"; set -u
  echo "== cutadapt $(cutadapt --version); $(vsearch --version 2>&1 | head -1)"
  # GTDB SSU: the SingleM metapackage's release if published, else the latest
  rel="$(basename "$(cat "${REPO_ROOT}/data/reference/singlem/METAPACKAGE" 2>/dev/null || echo r0)" | grep -o 'GTDB_r[0-9]*' | tr -dc '0-9' || true)"
  if [ ! -s "${REF}/gtdb_ssu.sintax.fa" ]; then
    got=""
    for base in "https://data.gtdb.ecogenomic.org/releases/release${rel}/${rel}.0/genomic_files_all/" \
                "https://data.ace.uq.edu.au/public/gtdb/data/releases/release${rel}/${rel}.0/genomic_files_all/" \
                "https://data.gtdb.ecogenomic.org/releases/latest/genomic_files_all/"; do
      f="$(curl -fsSL "${base}" 2>/dev/null | grep -o 'ssu_all[A-Za-z0-9_.]*\.fna\.gz' | sort -u | tail -1 || true)"
      if [ -n "${f}" ] && curl -fSL --retry 5 -o "${REF}/${f}" "${base}${f}"; then got="${base}${f}"; break; fi
    done
    [ -n "${got}" ] || { echo "GTDB SSU download failed" >&2; exit 1; }
    echo "${got}" > "${REF}/GTDB_SSU_SOURCE"
    python scripts/amplicon_16s.py sintax-gtdb "${REF}/${f}" "${REF}/gtdb_ssu.sintax.fa"
  fi
  echo "== GTDB SSU: $(cat "${REF}/GTDB_SSU_SOURCE")"
  if [ ! -s "${REF}/silva_138.2.sintax.fa" ]; then
    curl -fSL --retry 5 -o "${REF}/silva_nr99_v138.2_toGenus_trainset.fa.gz" \
      "https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz"
    python scripts/amplicon_16s.py sintax-silva "${REF}/silva_nr99_v138.2_toGenus_trainset.fa.gz" "${REF}/silva_138.2.sintax.fa"
  fi
  ls -la "${REF}"
  echo "Job finished: $(date)"
  exit 0
fi

set +u; conda activate "${AMP_ENV}"; set -u
D="${REPO_ROOT}/data/external/${SET}"
OUT="${D}/amplicon"
W="${TMPDIR}/amplicon_${SET}_${SLURM_JOB_ID:-local}"
mkdir -p "${OUT}" "${W}/runs"
echo "== cutadapt $(cutadapt --version); $(vsearch --version 2>&1 | head -1); GTDB SSU $(cat "${REF}/GTDB_SSU_SOURCE")"

# downloaded runs (both files verified by download_reads.sbatch)
python - "${D}" "${W}/runlist.tsv" <<'EOF'
import os, sys
import pandas as pd
d, out = sys.argv[1], sys.argv[2]
runs = pd.read_csv(f"{d}/reads/runs.csv", dtype=str)
rows, miss = [], 0
for _, r in runs.iterrows():
    f = [f"{d}/reads/fastq/" + u.rsplit("/", 1)[1] for u in r["fastq_ftp"].split(";")]
    r1 = [x for x in f if x.endswith("_1.fastq.gz")]; r2 = [x for x in f if x.endswith("_2.fastq.gz")]
    if len(r1) == 1 and len(r2) == 1 and os.path.exists(r1[0] + ".ok") and os.path.exists(r2[0] + ".ok"):
        rows.append((r["run_accession"], r1[0], r2[0]))
    else:
        miss += 1
pd.DataFrame(rows).to_csv(out, sep="\t", header=False, index=False)
print(f"{len(rows)} runs with both reads verified; {miss} missing")
EOF

# 1. primers
if [ -z "${FWD:-}" ] || [ -z "${REV:-}" ]; then
  python scripts/amplicon_16s.py primers "${W}/runlist.tsv" "${OUT}/primers.tsv"
  source "${OUT}/primers.env"
fi
rc() { echo "$1" | rev | tr 'ACGTRYKMBDHVN' 'TGCAYRMKVHDBN'; }
echo "== primers: ${FWD_NAME:-FWD} ${FWD} / ${REV_NAME:-REV} ${REV}"

# 2. per run
export FWD REV FWD_RC="$(rc "${FWD}")" REV_RC="$(rc "${REV}")" W
per_run() {
  set -euo pipefail
  run="$1"; r1="$2"; r2="$3"; o="${W}/runs/${run}"; mkdir -p "${o}"
  cutadapt -j 1 -e 0.12 --discard-untrimmed -m 100 \
    -a "${FWD};required...${REV_RC};optional" -A "${REV};required...${FWD_RC};optional" \
    -o "${o}/c1.fq.gz" -p "${o}/c2.fq.gz" "${r1}" "${r2}" > "${o}/cutadapt.log" 2>&1
  vsearch --fastq_mergepairs "${o}/c1.fq.gz" --reverse "${o}/c2.fq.gz" --threads 1 --fastq_minovlen 20 --fastq_maxdiffs 10 \
    --fastqout "${o}/m.fq" --quiet 2> "${o}/merge.log"
  vsearch --fastq_filter "${o}/m.fq" --fastq_maxee 1 --fastq_minlen 200 --fastq_maxns 0 --relabel "${run}." \
    --fasta_width 0 --fastaout "${o}/f.fa" --quiet 2> "${o}/filter.log"
  raw=$(( $(zcat "${r1}" | wc -l) / 4 ))
  prim=$(( $(zcat "${o}/c1.fq.gz" | wc -l) / 4 ))
  mer=$(( $(wc -l < "${o}/m.fq") / 4 ))
  fil=$(grep -c '^>' "${o}/f.fa" || true)
  printf "%s\t%s\t%s\t%s\t%s\n" "${run}" "${raw}" "${prim}" "${mer}" "${fil}" > "${o}/steps.tsv"
  rm -f "${o}/c1.fq.gz" "${o}/c2.fq.gz" "${o}/m.fq"
}
export -f per_run
cut -f1-3 "${W}/runlist.tsv" | xargs -P "${THREADS}" -L 1 bash -c 'per_run "$0" "$1" "$2" || echo "  $0: FAILED (see its logs)" >&2' || true
{ printf "run\tread_pairs\twith_primers\tmerged\tfiltered\n"; cat "${W}"/runs/*/steps.tsv; } > "${W}/read_steps.tsv"
echo "== per-run steps done: $(($(wc -l < "${W}/read_steps.tsv") - 1)) runs"

# 3. ASVs
cat "${W}"/runs/*/f.fa > "${W}/all.fa"
vsearch --derep_fulllength "${W}/all.fa" --sizeout --minuniquesize 2 --threads "${THREADS}" --output "${W}/uniq.fa" 2> "${W}/derep.log"
vsearch --cluster_unoise "${W}/uniq.fa" --minsize 8 --unoise_alpha 2 --threads "${THREADS}" --centroids "${W}/denoised.fa" 2> "${W}/unoise.log"
vsearch --uchime3_denovo "${W}/denoised.fa" --nonchimeras "${W}/nonchim.fa" 2> "${W}/uchime.log"
vsearch --sortbysize "${W}/nonchim.fa" --relabel ASV_ --fasta_width 0 --output "${OUT}/asvs.fa" 2> "${W}/relabel.log"
vsearch --usearch_global "${W}/all.fa" --db "${OUT}/asvs.fa" --id 0.97 --strand plus --threads "${THREADS}" \
  --otutabout "${W}/asv_table.tsv" 2> "${W}/map.log"
sed -i 's/^#OTU ID/asv/' "${W}/asv_table.tsv"
echo "== ASVs: $(grep -c '^>' "${OUT}/asvs.fa"); $(grep -E 'Matching unique query sequences' "${W}/map.log" || true)"

# 4. taxonomy
vsearch --sintax "${OUT}/asvs.fa" --db "${REF}/gtdb_ssu.sintax.fa" --sintax_cutoff 0.8 --strand plus --threads "${THREADS}" \
  --tabbedout "${W}/sintax_gtdb.tsv" 2> "${W}/sintax_gtdb.log"
vsearch --sintax "${OUT}/asvs.fa" --db "${REF}/silva_138.2.sintax.fa" --sintax_cutoff 0.8 --strand plus --threads "${THREADS}" \
  --tabbedout "${W}/sintax_silva.tsv" 2> "${W}/sintax_silva.log"

# 5. tables
python scripts/amplicon_16s.py tables "${W}" "${OUT}"
gzip -c "${W}/asv_table.tsv" > "${OUT}/asv_table.tsv.gz"
cp "${W}/sintax_gtdb.tsv" "${W}/sintax_silva.tsv" "${OUT}/"
echo "== one run's cutadapt report:"; grep -E "Total read pairs|Pairs written" "$(ls "${W}"/runs/*/cutadapt.log | head -1)" || true
rm -rf "${W}"
echo "Job finished: $(date)"
