# Running on the morrill cluster (HPC2, Mississippi State)

Operating notes for this project on the cluster, for the project owner and for any
assistant or agent picking the work up. General step-by-step instructions are in
[README.md](README.md); this file is what is specific to this cluster and this
account.

## Access

- Host `orion-login.hpc.msstate.edu` (SSH alias `hpc2`), user `hmp278`.
- Login is password plus Duo; there is no key-based or non-interactive path. **An
  agent cannot log in.** The working loop is: the agent writes and pushes code, the
  owner pulls on the cluster, submits jobs, and pastes job logs back.
- SLURM allocation: `191001-364393`. Pass it on the command line
  (`sbatch --account=191001-364393 ...`); it is not written into `#SBATCH` headers.
- Repo on the cluster: `/scratch/morrill/users/hmp278/biogoship_granite_kegg`.
  There is no sync with the local copy: `git pull` there after every push.

## Rules that have bitten before

- **`$HOME` is at quota. Nothing may be written there.** Everything goes under
  `/scratch/morrill/users/hmp278/`: data, model weights, Python environments,
  caches, temporary files. A write of even a few kilobytes to `$HOME` fails with
  `[Errno 122] Disk quota exceeded`. `cluster/env.sh` redirects `XDG_CACHE_HOME`,
  `MPLCONFIGDIR`, `HF_HOME`, `PIP_CACHE_DIR`, `CONDA_PKGS_DIRS` and `TMPDIR` to
  scratch, and sets `PYTHONNOUSERSITE=1`.
- **Do not create environments with `conda create`.** Even with `-p` pointing at
  scratch and the package cache on scratch, conda writes its own bookkeeping
  under `$HOME` (`~/.conda/environments.txt`, among others) and dies on the
  quota; this is what failed on 2026-10-13. Build environments as plain virtual
  environments instead: `<python on scratch> -m venv /scratch/.../conda_envs/<name>`
  followed by `pip install` with `PIP_CACHE_DIR` and `TMPDIR` on scratch.
  Activating an *existing* conda environment is fine.
- **Always `cd` into the repo before `sbatch`.** SLURM runs a spooled copy of the
  script, so `$0` does not point at the repo; the jobs use `$SLURM_SUBMIT_DIR`.
- **`conda` is not on `PATH`.** To use a conda environment, jobs source
  `/scratch/morrill/users/hmp278/miniforge3/etc/profile.d/conda.sh` and activate
  it by full path, then check that `sys.prefix` matches. Never activate by name:
  same-named environments exist under `$HOME`.
- **Every job requests `--time=48:00:00`.** There is no penalty, and it avoids jobs
  being killed during slow downloads.
- **Only the `service` partition has internet.** GPU and CPU nodes do not, so
  anything that downloads (data, pip packages, model weights) must run there first.
- Check free space before big downloads: `df -h /scratch/morrill/users/hmp278/`.

## Partitions

| Partition | Internet | Use |
|---|---|---|
| `service` | yes | downloads, environment setup, light processing (lands on a data-transfer node) |
| `gpu-a100` | no | GPU jobs (`--gres=gpu:1`) |
| `morrill` | no | CPU-only work |

Confirm with `sinfo` if a submission is rejected.

## Environments

| Environment | Path | Used by |
|---|---|---|
| `faire-agent` (pre-existing, shared) | `/scratch/morrill/users/hmp278/conda_envs/faire-agent` | product download and tiling (needs only numpy, h5py) |
| `biogoship` (this project) | `/scratch/morrill/users/hmp278/conda_envs/biogoship` | back-tracking (OceanParcels, Copernicus Marine toolbox) and Granite embeddings (torch, TerraTorch) |

`biogoship` is a plain virtual environment (pip, not conda), built by
`cluster/setup_env.sbatch` on top of the Python 3.11 in `faire-agent`;
`cluster/cache_granite.sbatch` adds TerraTorch to it. `cluster/env.sh` activates
either kind: a directory with `pyvenv.cfg` is sourced as a virtual environment,
anything else goes through `conda activate`. Any job can be pointed at another environment with
`--export=ALL,BGS_CONDA_ENV=/full/path`.

Version constraint to keep: OceanParcels 3 requires zarr 2, and xarray from 2026
onward only works with zarr 3. Unpinned, pip installs both and the Copernicus
Marine download fails with `open_group() got an unexpected keyword argument
'zarr_format'`. `cluster/env_packages.txt` therefore holds `xarray<2026` and
`zarr<3`. Re-running `setup_env.sbatch` applies changes to that file.

## Credentials

`cdse_credentials.sh` in the repo root (gitignored, `chmod 600`), copied from
`cdse_credentials.sh.example`. It holds two logins: Copernicus Data Space
(Sentinel-3) and Copernicus Marine (currents).

## Where things stand (2026-10-26)

1. `fill_missing_sst.sbatch` (5c): first run hit the 48 h limit mid-fetch.
   Resubmit; it skips tiles already in `data/sst_fill_log.csv` and continues.
   It ends by refreshing the tile manifest and raw features.
2. `faire_search.sbatch` (F1): re-run after `git pull` so it searches the 1,147
   surface sites (cached; minutes). The log's first line must say 1,147 sites.
3. `download_products.sbatch` with `MANIFEST_DIR=data/faire/manifests` (~980 GB,
   kept). Can run alongside 1 with `CONNECTIONS=2`: Copernicus allows 4
   downloads at once per account.
4. After 1 finishes: `embed_tiles.sbatch` (6), then bring back the embeddings
   bundle and `tile_raw_features.csv` for the comparison tables.
5. After 3 finishes: `download_tiles.sbatch` with `POSITIONS=fixed`,
   `MANIFEST_DIR=data/faire/manifests`, `DATA_DIR=data/faire`.
6. Advected tiles for the FAIRe cruises: `backtrack.sbatch` with
   `MANIFEST_DIR=data/faire/manifests,DATA_DIR=data/faire` (currents and tracks),
   then `download_tiles.sbatch` with `POSITIONS=advected` and the same two
   settings. Crosses the dateline on P02, P04E and HLY2202 (handled: those
   currents are stored in 0-360); P04E uses the near-real-time currents.

## Jobs, in order

All submitted from the repo root as `sbatch --account=191001-364393 cluster/<job>`.
Logs go to `logs/<job name>_<job id>.out` and `.err`.

| # | Job | Partition | What it does | Status (2026-10-13) |
|---|---|---|---|---|
| 1 | `download_products.sbatch` | service | all candidate OLCI scenes and SST files, about 300 GB, to `data/products/` | completed |
| 2 | `setup_env.sbatch` | service | creates the `biogoship` environment | built 2026-10-13 with venv + pip (the first, conda, attempt failed on the `$HOME` quota). Needs one re-run to pick up the xarray pin below |
| 3 | `backtrack.sbatch` | service | downloads currents, back-tracks every site, writes `data/manifests/advected_positions.csv` | done 2026-10-13 on real currents: all 3,727 pairs resolved, 7-day tracks complete |
| 4 | `download_tiles.sbatch` | service | cuts tiles at fixed and advected positions; checks cloud cover | fixed position run 2026-10-13 done 2026-10-13 for both positions within the original window: fixed 614 samples, advected 611, both 589 |
| 4b | `extend_search.sbatch` | service | for sites without a clear advected tile, finds scenes further out along the water's track; then rerun 1 and 4 | not run |
| 5 | `cache_granite.sbatch` | service | installs TerraTorch, caches the Granite checkpoint, test-loads the encoder | done 2026-10-13; encoder loads cleanly |
| 6 | `embed_tiles.sbatch` | gpu-a100 | embeddings for every clear tile | done 2026-10-20: 3,503 tiles in 101 s |
| 6b | `check_granite_inputs.sbatch` | morrill (CPU) | due diligence: tiles vs the model's config, and MAE reconstruction under different gap-filling conventions | done 2026-10-20 (job 80958): inputs match; keep current gap filling |
| 5c | `fill_missing_sst.sbatch` | service | fills tiles without SST from the nearest-in-time daytime SLSTR overpass of the same spot (120 h window; redoes night fills; skips overpasses already tried); refreshes manifest and raw features; then re-run 6 | first run hit the 48 h limit (2026-10-25) while still fetching; resubmit, it resumes per tile |
| 2b | `attach_cchdo.sbatch` | service | CCHDO bottle chemistry for the original cruises' samples (station or nearest cast) -> `data/manifests/biogoship_samples_cchdo.csv` | done 2026-10-23 (604 matched by station or nearest cast) |
| F1 | `faire_search.sbatch` | service | Sentinel-3 search for the FAIRe-listed sequenced samples of the newer cruises (1,147 surface sites; `data/faire/` comes with git pull), download size; then `download_products.sbatch` with `MANIFEST_DIR=data/faire/manifests` (archives kept until fixed and advected tiles are cut; ~980 GB), then `download_tiles.sbatch` with `MANIFEST_DIR=data/faire/manifests,DATA_DIR=data/faire` | search done 2026-10-23 for 1,193 sites; re-run for 1,147 |
| N1 | `new_cruises.sbatch` | service | newer cruises: CCHDO + SeaBASS candidate events (superseded by F1 for satellite matching; still the source of the SeaBASS HPLC and underway tables) | builder done 2026-10-23; its scene search was cancelled (F1 replaces it) |
| N2 | `download_products.sbatch` with `MANIFEST_DIR=data/new_cruises/manifests` | service | Sentinel-3 archives for the newer cruises | not run |
| X0 | `download_reference.sbatch` | service | Bio-GO-SHIP mapping reference from the team's Google Drive with rclone (one-time `rclone config` in the script header) to `data/reference/biogoship_2026/`: `biogoship_2026_database_v2.mmi`, taxonomy and eggNOG tables | done 2026-11-17 (job 88365, 4 h): 605 GB, MD5-checked by rclone; RESULTS.md R32 |
| X1 | `download_reads.sbatch` | service | raw reads of the external test sets (Tara Pacific 84 runs 1.74 TB, JGI 90 runs 0.53 TB, EMO BON 131 runs 1.19 TB; ENA, MD5-checked, resumable) (OMDB v2.0 NR95 only with `OMDB=1`); lists from `scripts/build_read_manifests.py` (committed); RESULTS.md R31 | written 2026-11-17, not run; check the scratch quota first (about 3.5 TB) |
| X2 | `setup_mapping_env.sbatch` | service | conda env `conda_envs/bgs-mapping` (minimap2 2.28, samtools 1.18, trimmomatic 0.39; HOME pointed at scratch while conda runs) and MD5 check of the copy of biogoship-metagenomics @ 402e528 (scp'd from the Mac to `/scratch/morrill/users/hmp278/biogoship-metagenomics`); prints morrill node sizes | done 2026-11-28 (job 89983): minimap2 2.28-r1209, samtools 1.18, trimmomatic 0.39, Python 3.11.9; pipeline copy 402e528, 4 MD5s OK; morrill partition listed 1 node, 64 cores, 257,524 MB |
| X3 | `map_reads.sbatch` | morrill | array, one task per run: their trimmomatic -> minimap2 -ax sr (v2.mmi) -> filter_sam_header.py -> sort -> samtools coverage/flagstat, in chunks of 50 M pairs (resumable per chunk); `bash cluster/map_reads.sbatch --list` first; pilot `--array=0` (smallest run); full run packed with `TASKS=61` | pilot done 2026-11-28 (job 90034: 3.85 h, 23.8 GB peak); full array reported finished by the user 2026-11-30; 3 late downloads still to list and map |
| X4 | `count_reads.sbatch` | morrill | array over the same list: their count_biogoship_annotations.py and count_biogoship_taxa.py at coverage 0 and 50 -> `data/external/<set>/ko_pipeline/cov{0,50}/<run>/`; `RUNLIST=... bash cluster/count_reads.sbatch --status` counts mapped/counted runs per set; pilot one task, check MaxRSS, then `--array=0-60 ... TASKS=61` | done 2026-11-30 (job 90181; user report) |
| X5 | `pack_external_counts.sbatch` | morrill | tars per set: KO counts per taxon + taxon abundances, all levels, cov0 and cov50, and mapping summaries -> `data/external/packs/<set>_counts.tar` + `status.tsv`; then scp to the Mac | done: external sets 2026-11-30 (tars deleted after unpacking); biogoship_check 2026-12-01 |
| X6 | (X1, X3, X4, X5 with `SETS=biogoship_check`) | service / morrill | processing check (R92): 16 public Bio-GO-SHIP libraries (NovaSeq 6000 cruises, PRJNA656268) re-run through our pipeline; 8 'small' (<= 18 M pairs, whole library mapped) and 8 'large' (>= 30 M pairs, cut to 20 M); list from `scripts/build_bgs_check_set.py` (committed: data/external/biogoship_check/) | done 2026-12-01; tar back and unpacked into data/external/biogoship_check/; analysed in R96 |
| X7 | `harmonize_reads.sbatch` (then X3, X4, X5 on its lists) | morrill | harmonization test (R99): 80 external runs (Tara 30, EMO BON 0.2-3 um 30, Monterey 20; `data/external/harmonize/plan.tsv`) made to look like Bio-GO-SHIP reads: `harmonize_d` (pairs for 3.42 M KO counts), `harmonize_p` (9.67 M pairs), `harmonize_dl` (9.67 M pairs truncated to the Bio-GO-SHIP post-trim lengths). Order: git pull; `MODE=lengths` (one job); make array `--array=0-79%40`; `bash cluster/harmonize_reads.sbatch --list` prints map / count / pack per variant; status `--status`. Paste back: the lengths job's last lines (mean lengths, trim stats), `--status`, then scp `data/external/packs/harmonize_*_counts.tar` | done 2026-12-02 (all 80 runs × d, p, dl mapped and counted; tars unpacked into data/external/harmonize_{d,p,dl}, tars can be deleted on Morrill; results R103) |
| X8 | `external_tiles.sbatch` then `external_embed.sbatch`, both with `SETS=ocean_reference` | service, then gpu-a100 | ocean-wide reference draw of Granite tiles (R106, next-paper sampling design): 6,000 random ocean points weighted by area (500 anchors at random days 2016-06 to 2025-06, each with 11 more points within 400 km on the same day so they share scenes), sites from `scripts/build_ocean_reference.py` (committed: `data/external/ocean_reference/`). **Changed 2026-12-02: no SLSTR download, all-OSTIA SST** (SLSTR is slow and often missing; Granite without a temperature channel gives badly shifted embeddings, so SST must be filled, not dropped). Order: git pull; `scancel` the running tiles job (cut tiles are kept; the job resumes); `sbatch --account=191001-364393 --export=ALL,SETS=ocean_reference,MAX_DAYS=0.5,NO_SST=1,OSTIA_ONLY=1 cluster/external_tiles.sbatch` (the log's first line should say `SLSTR download: --no-sst; fill: --ostia-only --overwrite`; the fill step should print `No tile has paired SLSTR SST: offset -0.142 K` or, for tiles cut before the switch, still give every tile offset kind `default`) (about 1,500 OLCI scenes plus their SLSTR orbits; roughly 0.5-1 TB fetched, deleted after cutting; resumable, resubmit if it hits 48 h); after a few hours check `tail logs/bgs_ext_tiles_<jobid>.out` and the scene count in `data/external/ocean_reference/manifests/products.csv`; then `sbatch --account=191001-364393 --export=ALL,SETS=ocean_reference cluster/external_embed.sbatch`. Paste back / scp: `data/external/ocean_reference/manifests/{site_tile_status.csv, products.csv, biogoship_tile_manifest_sst_l4.csv}`, `data/external/ocean_reference/embeddings_sst_l4/` (bundle zip + tile_raw_features.csv), `data/external/ocean_reference/sst_l4_log.csv` | done 2026-12-03 (all-OSTIA tiles; embed job 92762, 2,044 tiles, 1,810 best clear); copied back as `x8_ocean_reference.tar` and unpacked; results R111 |
| X9a | `cluster/sst_ostia_control.sbatch` | service | all-OSTIA control for the coverage project: copies of the Bio-GO-SHIP (`data/tiles`), FAIRe (`data/faire/tiles`) and external tiles with every SST pixel = OSTIA − 0.142 K (`fill_sst_l4.py --ostia-only`), as the X8 reference tiles, so both sides of the coverage comparison have the same SST source; reuses the OSTIA files already downloaded; writes `*/tiles_sst_ostia/`, `*_sst_ostia.csv` manifests, `*/sst_ostia_log.csv`, `*/embeddings_sst_ostia/tile_raw_features.csv`. `sbatch --account=191001-364393 cluster/sst_ostia_control.sbatch`. Can run alongside X8 | done 2026-12-02 (job 92755; all tiles offset `default`, 0 SST gaps) |
| X9b | `cluster/embed_sst_ostia.sbatch` | gpu-a100 | Granite embeddings of the X9a tiles. `sbatch --account=191001-364393 --dependency=afterok:<X9a job id> cluster/embed_sst_ostia.sbatch`. Paste back / scp: `data/embeddings_sst_ostia/`, `data/faire/embeddings_sst_ostia/`, `data/external/<set>/embeddings_sst_ostia/` (bundle zip + tile_raw_features.csv each), `data/sst_ostia_log.csv`, `data/faire/sst_ostia_log.csv`, `data/external/<set>/sst_ostia_log.csv`, and the `*_sst_ostia.csv` manifests | done 2026-12-02 (job 92756); copied back as `x9_sst_ostia.tar` and unpacked; results R110 |
| X10 | `cluster/seasonal_tiles.sbatch` then `external_embed.sbatch` with `SETS=seasonal_reference` | service, then gpu-a100 | seasonal, cloud-free reference draw for the coverage project (replaces X8's one random day per anchor; COVERAGE_PROJECT.md). Points (in git, `scripts/build_seasonal_reference.py`): 400 coastal anchors 5-100 km offshore (Natural Earth 10 m) + 250 of the X8 open-ocean anchors, 12 points each, 7,800 points. Per anchor and season (DJF/MAM/JJA/SON, any year 2019-2024): the clearest overpass by the catalogue's EFR brightCover, retried on the next-clearest (>= 10 days apart) until >= 6 of 12 points are clear, at most 3 tries. All-OSTIA SST, no SLSTR. Order: git pull; `sbatch --account=191001-364393 cluster/seasonal_tiles.sbatch` (step 1, catalogue ranking, ~2-3 h; round 1 ~3,400 scenes ≈ 31 h at X8's 33 s/scene, so expect one resubmit; each round prints the state per stratum; resumable, resubmit if it hits 48 h); when it ends with `Job finished`, `sbatch --account=191001-364393 --export=ALL,SETS=seasonal_reference cluster/external_embed.sbatch`. Paste back: the `===== final state` table from the .out; tar of `data/external/seasonal_reference/{manifests/*.csv, tile_log.csv, sst_l4_log.csv, embeddings_sst_l4/}` | rounds 2-3 done and embedded 2026-12-07 (R117): 23,931 of 31,200 point-seasons clear. SST bug: 2,883 retry tiles embedded without SST (stale OSTIA cache, fixed in fill_sst_l4.py). Next: git pull; `jid=$(sbatch --parsable --account=191001-364393 cluster/seasonal_sst_refill.sbatch)`; `sbatch --account=191001-364393 --dependency=afterok:${jid} --export=ALL,SETS=seasonal_reference cluster/external_embed.sbatch`. Paste back: tail of the refill .out; bring back embeddings_sst_l4/, manifests/*.csv, tile_log.csv, sst_l4_log.csv, product_log.csv. 2026-12-07 (R118): files returned were still the broken ones (embeddings byte-identical, same 5,652 tiles without OSTIA): check that the refill ran (`sacct`, its .out). Refill + embed back later 2026-12-07 (R120): 25,214 of 25,229 tiles with SST; X10 complete |
| X11 | `setup_singlem_env.sbatch`, `download_reads.sbatch` (`SETS=biogoship_public`), `singlem_profile.sbatch` | service, service, morrill | profiler test for adding samples (R119): SingleM (GTDB) on raw reads; first the 16 R92 libraries (pilot, `biogoship_check`), then the 935 public Bio-GO-SHIP KO-target libraries (1.60 TB; `scripts/build_bgs_public_set.py`, committed list `data/external/biogoship_public/`). Order: git pull; (a) `sbatch --account=191001-364393 cluster/setup_singlem_env.sbatch`; at the same time (b) `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_public,PARALLEL=4 cluster/download_reads.sbatch` (check space first: `df -h .`; `du -sh data/external/*/reads/fastq`); (c) after (a): `SETS=biogoship_check bash cluster/singlem_profile.sbatch --list`, then `sbatch --account=191001-364393 --array=0-15 --export=ALL,RUNLIST=logs/singlem_runs_<stamp>.tsv,TASKS=16 cluster/singlem_profile.sbatch` (if the check reads are gone: download them first with `SETS=biogoship_check`); (d) while (b) runs: `SETS=biogoship_public bash cluster/singlem_profile.sbatch --list`, `sbatch --account=191001-364393 --array=0-39 --export=ALL,RUNLIST=...,TASKS=40,DELETE_FASTQ=1 cluster/singlem_profile.sbatch`; repeat list + submit until `--status` shows all 935 profiled. Paste back: tail of (a) (singlem version, metapackage name); the pilot .out lines (seconds per run); `tar cf singlem_biogoship_check.tar data/external/biogoship_check/singlem` and later `singlem_biogoship_public.tar` | (a) done 2026-12-07 (job 94518): singlem 0.21.4, metapackage S6.5.0.GTDB_r232.metapackage_20260319 (9.7 GB); scratch 283 T free. (b) job 94526: ENA https refused / reset (curl 7, 56); resubmitted with `PROTO=ftp,PARALLEL=2`, running. (c) pilot done (job 94564; ~190 s per Gbp at 16 threads). (d) first public batch submitted on 10 ready runs (list 20261207_185805); re-list as downloads finish |
| X12 | `download_reads.sbatch` + `singlem_profile.sbatch` on `tara_pacific,emo_bon,jgi_flinkstrom`, `faire_metagenomes`, `biogoship_16s` | service / morrill | next steps after X11 (R122): SingleM on the three external sets, then the first new metagenome set (7 FAIRe studies, 332 runs, 230 site-days; 0.65 TB at 20 M pairs), and the download of Bio-GO-SHIP's 16S amplicons (465 runs, 2.4 GB; 443 with a public metagenome) for the harmonization test. Order: git pull; (a) `SETS=tara_pacific,emo_bon,jgi_flinkstrom bash cluster/singlem_profile.sbatch --list`: if runs are `ready`, submit `sbatch --account=191001-364393 --array=0-19 --export=ALL,RUNLIST=logs/singlem_runs_<stamp>.tsv,TASKS=20 cluster/singlem_profile.sbatch` (no DELETE_FASTQ: keep these reads); if `waiting`, first `sbatch --account=191001-364393 --export=ALL,SETS=tara_pacific,emo_bon,jgi_flinkstrom,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch`; (b) after the biogoship_public download ends: `sbatch --account=191001-364393 --export=ALL,SETS=faire_metagenomes,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch`, then list + profile as X11 (d) with `SETS=faire_metagenomes`, without DELETE_FASTQ (0.65 TB; keep until the R119 test passes). Update 2026-12-09: fine to start now, alongside the X15 re-download, rather than after biogoship_public; (c) any time: `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_16s,PROTO=ftp,PARALLEL=2 cluster/download_reads.sbatch` (amplicon processing job to come). Paste back: `--list` / `--status` lines; tars of `data/external/<set>/singlem` | written 2026-12-07 |
| X13 | `amplicon_16s.sbatch` (MODE=setup, then run) on `biogoship_16s`; `scripts/singlem_check.py` | service / morrill | R123: 16S amplicons -> ASVs -> GTDB genera for the harmonization test, and a health + agreement check of the SingleM profiles done so far. Order: git pull; (a) `SETS=biogoship_public,tara_pacific,emo_bon,jgi_flinkstrom bash cluster/singlem_profile.sbatch --check` on the login node (minutes), paste back the summaries; (b) `sbatch --account=191001-364393 --partition=service --export=ALL,MODE=setup cluster/amplicon_16s.sbatch` (env + GTDB SSU + SILVA, internet); (c) after it: `sbatch --account=191001-364393 --export=ALL,SET=biogoship_16s cluster/amplicon_16s.sbatch`; (d) recommended: further biogoship_public profiling submissions without DELETE_FASTQ until the R119 test passes. Paste back: the setup .out (GTDB SSU source), the run .out (primer table, ASVs, summary); tar `data/external/biogoship_16s/amplicon` and `data/external/biogoship_public/singlem`. Check run 1 back (R123): external sets agree with KO genera (Spearman 0.83-0.85); failures to diagnose: rerun `--check` (now prints each failure's error line), then re-list and resubmit the failed runs (their reads are still on disk). Check run 2 (R123): all 25 external failures are `diamond blastx` errors (cause now printed by `--check`); biogoship_public runs.csv fixed (24 C13.5 v2 libraries had the v1 run): after the current download ends, rerun `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_public,PROTO=ftp,PARALLEL=2 cluster/download_reads.sbatch` to fetch the 24 v2 runs (38.6 GB) | written 2026-12-08 |
| X14 | `diamond_debug.sbatch` | morrill | R125: SingleM's diamond prefilter fails (exit 1) on 25 external runs, also after a retry with 96 G (job 96474; e.g. emo_bon ERR14888978 on the _2 file); SingleM keeps no stderr. This reruns the exact diamond command on one failing file with its stderr kept and checks the file (gzip, read lengths, characters, seq/qual lengths). `sbatch --account=191001-364393 --export=ALL,SET=emo_bon,RUN=ERR14888978 cluster/diamond_debug.sbatch`. Paste back the .out. **Done (job 96519): the read file is malformed FASTQ (subsample bug), see X15** | written 2026-12-09 |
| X15 | `validate_fastq.sbatch`, then `download_reads.sbatch` and `singlem_profile.sbatch` | morrill / service / morrill | R125: the 25 SingleM failures are malformed subsampled FASTQ files (the KO pipeline read only their clean start). git pull; (a) `sbatch --account=191001-364393 --export=ALL,SETS=tara_pacific,emo_bon,jgi_flinkstrom,faire_metagenomes,FIX=1 cluster/validate_fastq.sbatch` (expect 25 malformed in the first three sets; faire_metagenomes if already downloaded); (b) after it: `sbatch --account=191001-364393 --export=ALL,SETS=tara_pacific,emo_bon,jgi_flinkstrom,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=20000000 cluster/download_reads.sbatch` (and faire_metagenomes if any were set aside); (c) `SETS=tara_pacific,emo_bon,jgi_flinkstrom bash cluster/singlem_profile.sbatch --list`, submit as before; (d) `--check`. Paste back: the validation summary, the --check summary | written 2026-12-09 |
| X16 | `cluster/redo_malformed.sh`, then X3 `map_reads.sbatch`, X4 `count_reads.sbatch`, X5 `pack_external_counts.sbatch` on the 25 runs only | login / morrill / morrill / morrill | current paper (NOTE_external_reads_malformed.md, R125): redo the KO counts of the 25 external runs that were malformed, from the X15 re-downloads. git pull; (a) `bash cluster/redo_malformed.sh --aside` (checks the new files have .ok, moves old mapping/ and ko_pipeline/cov{0,50}/ of each run to data/external/<set>/malformed_old/, writes logs/redo_malformed_runs.tsv, prints the next lines); (b) `sbatch --account=191001-364393 --mem=48G --array=0-24 --export=ALL,RUNLIST=logs/redo_malformed_runs.tsv cluster/map_reads.sbatch`; (c) `bash cluster/redo_malformed.sh --status` (pairs_in ~20 M each, or the run's total if smaller); (d) `sbatch --account=191001-364393 --array=0-24 --export=ALL,RUNLIST=logs/redo_malformed_runs.tsv cluster/count_reads.sbatch`; (e) `sbatch --account=191001-364393 --export=ALL,RUNLIST=logs/redo_malformed_runs.tsv cluster/pack_external_counts.sbatch` (tars hold only these 25 runs), then scp the three `<set>_counts.tar` and `status.tsv` to the Mac. Harmonization test (R99/X7): its 6 affected runs are dropped locally, not redone. Paste back: the --aside summary, --status table, the pack log | done 2026-12-11: 24 of 25 runs re-mapped and counted (20 M pairs each); ERR12071049 mapped but not counted (its sample has no tile, so unused; old files kept); packs unpacked on the Mac, results rebuilt (RESULTS.md R105 addendum); tars can be deleted on Morrill |
| X17 | `setup_kraken2.sbatch`, `download_reads.sbatch` (`SETS=biogoship_public`, 5 M pairs), `kraken2_profile.sbatch` | service / service / morrill (whole big-memory nodes) | R130: Kraken2 + Bracken pilot (GTDB r226 prebuilt index, 644 GB in RAM) after SingleM failed the R119 bar (R127, R128). git pull; (a) `sbatch --account=191001-364393 cluster/setup_kraken2.sbatch` (conda env; 501 GB download, resumable: re-submit the same command if it stops at 48 h; unpack, MD5 check; prints node memory per partition); at the same time (b) the reads again (biogoship_public was profiled with DELETE_FASTQ=1): `sbatch --account=191001-364393 --export=ALL,SETS=biogoship_public,PROTO=ftp,PARALLEL=2,SUBSAMPLE_PAIRS=5000000,SKIP_PROFILED=0 cluster/download_reads.sbatch` (first 5 M pairs per run, ~0.7 TB; SKIP_PROFILED=0 because SingleM already profiled them); (c) once (a) prints `Job finished` and reads are in: `SETS=biogoship_public bash cluster/kraken2_profile.sbatch --list`, then `sbatch --account=191001-364393 --array=0-3 --export=ALL,RUNLIST=logs/kraken2_runs_<stamp>.tsv,TASKS=4 cluster/kraken2_profile.sbatch` (each task takes a whole node and needs MemTotal > ~680 GB; if the partition's nodes are smaller, the job stops with a message; paste the sinfo lines from (a)); re-list as the download goes on. Do not delete these reads. Paste back: the sinfo and MD5 lines of (a), one kraken2 task .out head (memory, cache time, first runs), `--status`; tar `data/external/biogoship_public/kraken2` | written 2026-12-17 |
| P1 | `cluster/model_fields_external.sbatch` | service | current paper, state naming (R95 addendum): GLORYS12 + PISCES values (temperature, salinity, mixed-layer depth, nitrate, phosphate, chlorophyll, NPP, ...) at every Tara Pacific, EMO BON and JGI sample, same extractor and settings as the Bio-GO-SHIP `model_fields.sbatch` run, so all four datasets share one set of variables (JGI has no measured metadata). Reads the external `biogoship_tile_manifest_sst_l4.csv` manifests already on Morrill (not in git). Needs internet and `cdse_credentials.sh`. Order: git pull; `sbatch --account=191001-364393 cluster/model_fields_external.sbatch` (~1,000 samples; a few hours; resumable, resubmit with the same command if it stops). Paste back: the last 20 lines of the .out; scp `data/model_fields_external/` (sample_model_fields.csv, sample_model_fields_long.csv, provenance.json) | done 2026-12-04 (job 92768; 470 external samples; copied back to data/model_fields_external/; results R95 addendum part 3) |
| 7 | (no job) `python scripts/pool_tile_features.py` | login node is fine (a minute of file reading) | raw-channel summary per tile, for the baseline; copy `data/embeddings/tile_raw_features.csv` back | done 2026-10-20 |

Where things stand (2026-10-20): jobs 1 to 6 done (advected tiles for 663 of
721 sites; embeddings for all 3,503 tiles). The embedding bundle was copied back
and the first CatBoost comparison run locally. Next: step 7 on the cluster for
the raw-channel baseline.

Note: 4b rewrites `data/manifests/site_products.csv`, `products.csv` and
`advected_positions.csv` on the cluster, so the cluster copies of those tracked
files now differ from GitHub. `git pull` still works as long as nobody changes
them upstream; do not `git checkout` or `git reset` them on the cluster. To
publish the final versions, commit them from the cluster or copy them back.

Harmless messages in `.err` files: "unauthenticated requests to the HF Hub"
(set `HF_TOKEN` to silence it), "`torch.jit.script` is deprecated", and "Can't
initialize NVML" on nodes without a GPU.

Original plan (2026-10-13): finish the fixed case (4 with `RECHECK="cloudy edge"`,
to apply the 20 km rule to combinations tested before it existed), then 3, then 4
for the advected position, then 4b -> 1 -> 4 to widen the window for sites still
missing an advected tile, then 5 and 6.

Dependencies: 3 needs 2. 4 needs 1, and 3 for the advected tiles (it can run with
`POSITIONS=fixed` before 3, then again later to add the advected ones). 5 needs 2.
4b needs 3 and an advected run of 4. 6 needs 4 and 5. `search_products.sbatch` is optional; its outputs are committed.

Every job resumes when resubmitted: finished downloads, finished (site, scene,
position) checks and existing currents files are skipped.

## Checking a run

```bash
squeue -u $USER                                   # is it running
tail -n 30 logs/bgs_tiles_<jobid>.out             # progress and the final summary
tail -n 30 logs/bgs_tiles_<jobid>.err             # errors
python scripts/download_products.py --dry-run     # how many archives are on disk (no login needed)
```

When reporting back, paste the tail of both `.out` and `.err`. The summaries at
the end of the tile and manifest steps are the results that go into
[METHODS_RESULTS.md](METHODS_RESULTS.md).

To bring result tables back to the local copy, commit the small CSVs from the
cluster (`git add data/manifests && git commit && git push`) or copy them with
`scp`. Tiles, products, currents and embeddings are gitignored and stay on scratch.

## Lessons from this project

- A log file that is appended to across code versions must tolerate its own
  history. `data/tile_log.csv` gained columns twice; rows appended under an older
  header were misread. It is now read by field count and rewritten in the current
  layout automatically (`biogoship/tables.py`), with the original kept once as
  `tile_log.before_layout_update.csv`.
  The same bug came back in the hurdle fit (R65, job `bgs_hurdle`): rows of
  `fit_shard<i>.csv.partial` had 13 / 16 / 17 / 20 fields depending on which
  model blocks ran, so the final read-back failed after all fitting was done.
  Rule: any per-row append writes a fixed column list, every time.
- Hurdle array (`cluster/hurdle_fit.sbatch`, submitted 2026-11-24 with the old
  code): shards are expected to end FAILED with a pandas `ParserError` on the
  last line. The results are complete in the `.partial` files; copy
  `data/results/hurdle/fit_shard*.csv.partial` back and run
  `scripts/hurdle_kos.py --parts summary figure`, which reads them.
- Hurdle rerun with read-pair depth (R70/R71; `cluster/hurdle_read_pairs.sbatch`, 24 shards, both
  `hurdle_kos.py` and `hurdle_base.py` fits per shard). Inputs: `scp` `data/results/hurdle_rp_inputs.tar.gz` from
  the Mac to the repo on scratch and untar it in the repo root; delete the old `fit_shard*` / `base_shard*` files
  first (they used KO-read depth). Copy back `data/results/hurdle/fit_shard*.csv*` and `base_shard*.csv*`.
- Combination search (R73; `cluster/combo_search.sbatch`, target and shard count as arguments): `scp`
  `data/results/combo/inputs.npz` into `data/results/combo/` on scratch; C as `--array=0-63 ... C 64`, KOs as
  `--array=0-31 ... ko 32`. Copy back `data/results/combo/*_shard*.npz`.
- A job that skips work because "the file exists" must check the file is still
  what is needed. The currents files were kept from a run with a shorter time
  span; `download_currents.py` now checks coverage.

## Not yet verified on this cluster

- Authenticated Sentinel-3 download: verified (job 1 completed).
- Verified since: environment creation (venv), the Copernicus Marine download,
  OceanParcels on real currents, and reading real Sentinel-3 archives in the
  tile step.
- Still only tested offline or carried over from the Florida project: loading
  Granite through TerraTorch in this environment, and the wider scene search
  along tracks at full scale.
