# biogoship_granite_kegg

Predicting marine microbial community structure (NMF communities) and metabolic
potential (KEGG) from space, using Bio-GO-SHIP eDNA samples, Sentinel-3 ocean
colour and sea surface temperature, and the
[IBM Granite Geospatial Ocean](https://huggingface.co/ibm-granite/granite-geospatial-ocean)
foundation model.

This file is the how-to: what each step does and how to run it. The reasoning
behind the choices, and the results so far, are in
[METHODS_RESULTS.md](METHODS_RESULTS.md). Notes specific to the morrill cluster
(access, partitions, environments, job order and status) are in [CLUSTER.md](CLUSTER.md).
Figures, and the code that makes each one, are listed in [FIGURES.md](FIGURES.md); results with their settings in [RESULTS.md](RESULTS.md).

**Open issue (2026-12-09):** 25 external read files used by the external-dataset results were malformed; see
[NOTE_external_reads_malformed.md](NOTE_external_reads_malformed.md) for the runs affected and how to update the results.

The `sbatch` commands below use this project's allocation, `191001-364393`;
substitute your own.

## Pipeline

| Step | What it does | Script | Status |
|---|---|---|---|
| 1 | Build the sample and site manifests from public metadata | `scripts/build_sample_manifest.py` | done, output committed |
| 2 | Find the Sentinel-3 scenes covering each site | `scripts/search_products.py` | done, output committed |
| 3 | Download those scenes (OLCI + SST) | `scripts/download_products.py` | done on the cluster |
| 4 | Back-track each site's water to the time of every overpass | `scripts/download_currents.py`, `scripts/backtrack_sites.py` | ready to run on the cluster |
| 5 | Cut Granite-ready tiles at the sampling position and at the back-tracked position | `scripts/download_tiles.py`, `scripts/build_tile_manifest.py` | fixed position run; advected pending |
| 5b | For sites still without an advected tile, search further out along the water's track | `scripts/search_trajectory_products.py` | ready to run on the cluster |
| 6 | Tiles to Granite embeddings, for both positions | `scripts/embed_tiles.py` | done |
| 7 | Check the features carry signal: CatBoost on in-situ temperature and nutrients | `scripts/compare_feature_sets.py`, `scripts/pool_tile_features.py` | embeddings done; raw-channel baseline pending |
| 8 | Embeddings to NMF communities and KEGG profiles (CatBoost) | `scripts/compare_feature_sets.py --targets-csv` | waiting for NMF and KEGG tables |

## Repository layout

```
biogoship/            library code
  cdse.py             Copernicus login, catalogue search, downloads
  tiles.py            Sentinel-3 readers, quality masks, Granite normalisation
  advection.py        back-tracking with OceanParcels
  granite.py          Granite encoder loading and embedding
  tables.py           CSV, time and distance helpers
scripts/              one script per pipeline step (see table above)
cluster/              SLURM job scripts and shared environment setup
data/manifests/       small tables, committed
tests/                offline tests
METHODS_RESULTS.md    methods notes and results log
CLUSTER.md            how this project runs on the morrill cluster
```

Committed manifests in `data/manifests/`:

| File | One row per | Contents |
|---|---|---|
| `biogoship_samples.csv` | BioSample | position, time, section, depth, run accessions, `site_id` |
| `biogoship_sites.csv` | site (unique position and time) | the unit matched to satellite data |
| `site_products.csv` | (site, OLCI scene) | every candidate overpass and its time gap in hours |
| `products.csv` | OLCI scene | the scene and its paired SST orbit file |
| `advected_positions.csv` (after step 4) | (site, OLCI scene) | where the site's water was at the scene's sensing time |

## Requirements

Python 3.10 or newer. Steps 1-3 and 5 need only `numpy`, `h5py`, `certifi` and
`pandas`; step 4 also needs `xarray`, `netCDF4`, OceanParcels 3.x and the
Copernicus Marine toolbox; step 6 needs `torch`, `terratorch` and `huggingface_hub`.

```bash
pip install -r requirements.txt
python -m unittest discover -s tests     # offline tests, no network needed
```

Two free accounts are needed, both entered in `cdse_credentials.sh` (copy it from
`cdse_credentials.sh.example`):

- [Copernicus Data Space](https://dataspace.copernicus.eu) for Sentinel-3 (steps 3 and 5)
- [Copernicus Marine](https://marine.copernicus.eu) for surface currents (step 4)

Searching (step 2) needs neither.

## Steps 1 and 2: manifests and scene search

Already run; the outputs are committed. To rebuild them (any machine with
internet, no credentials, about five minutes):

```bash
python scripts/build_sample_manifest.py
python scripts/search_products.py --max-days 3 --section-max-days I09N=10
```

`--max-days` is the largest allowed gap between sampling and a satellite overpass.
`--section-max-days` widens it for one section.

## Step 3: download the Sentinel-3 scenes

Downloads every candidate scene within the time window of every site (all
overpasses within +/-3 days, not just the closest), so that a cloudy overpass can
be replaced by a clear one: 414 OLCI scenes and 218 SST orbit files, about 300 GB,
as complete product archives under `data/products/`.

On the cluster (SLURM). Jobs that need internet use the `service` partition.
Always `cd` into the repo before `sbatch`; the job scripts find the repo through
`$SLURM_SUBMIT_DIR`.

```bash
# once, on the login node
cd /scratch/morrill/users/$USER
git clone https://github.com/helloftroy/biogoship_granite_kegg.git
cd biogoship_granite_kegg
cp cdse_credentials.sh.example cdse_credentials.sh    # then edit: Copernicus login
chmod 600 cdse_credentials.sh
df -h .                                               # needs about 300 GB free

# smoke test: the first two scenes and their SST files (about 2 GB)
sbatch --account=191001-364393 --export=ALL,MAX_PRODUCTS=2 cluster/download_products.sbatch
tail -f logs/bgs_products_<jobid>.out

# everything; resubmit the same command to resume or to retry failures
sbatch --account=191001-364393 cluster/download_products.sbatch
```

Outputs:

- `data/products/olci/<product>.zip` and `data/products/sst/<product>.zip`
- `data/download_log.csv`, one line per download attempt

Options, passed with `--export=ALL,NAME=value`:

| Name | Default | Meaning |
|---|---|---|
| `MAX_PRODUCTS` | 0 (all) | only the first N OLCI scenes |
| `NO_SST` | 0 | set to 1 to skip the SST files |
| `CONNECTIONS` | 4 | parallel downloads; 4 is the Copernicus per-account limit |
| `BGS_CONDA_ENV` | `/scratch/morrill/users/$USER/conda_envs/faire-agent` | conda environment, by full path (step 4 defaults to `.../conda_envs/biogoship`) |

Anywhere else:

```bash
source cdse_credentials.sh
python scripts/download_products.py --dry-run     # counts and sizes only
python scripts/download_products.py
```

`cluster/env.sh` is shared by all jobs. It keeps caches and temporary files off
`$HOME`, activates the Python environment (conda or venv) by full path and checks
that the activation took effect, and installs `numpy`/`h5py` into it if they are
missing.

## Step 4: back-track the sampled water

A satellite overpass is hours to days away from sampling, and the water moves in
between. This step releases one particle per site at the sampling position and
time and advects it with surface currents, backward and forward, using
[OceanParcels](https://docs.oceanparcels.org). Each (site, scene) pair then gets
the position of that water at the scene's sensing time.

Currents: Copernicus Marine
[MULTIOBS_GLO_PHY_MYNRT_015_003](https://data.marine.copernicus.eu/product/MULTIOBS_GLO_PHY_MYNRT_015_003/description)
(GlobCurrent total velocity, 0.25 degree, daily); a few hundred MB for all sections.

```bash
# once: a project environment (venv on scratch) with OceanParcels and the Copernicus Marine toolbox
sbatch --account=191001-364393 cluster/setup_env.sbatch

# add your Copernicus Marine login to cdse_credentials.sh, then
sbatch --account=191001-364393 cluster/backtrack.sbatch
```

Outputs:

- `data/currents/currents_<section>.nc` the current fields
- `data/advection/trajectories.csv` hourly track for every site
- `data/manifests/advected_positions.csv` one row per (site, scene): advected
  position, straight-line displacement and path length in km, and a `status`

Each site is tracked 7 days backward and forward, longer than the +/-3 day overpass
window, so that step 5b can look for overpasses further out along the track.

Options (`--export=ALL,NAME=value`): `DEPTH_M` (15, or 0 for the surface level),
`MARGIN_DEG` (5; room around the sites for water to drift into), `TRACK_DAYS` (7).

Anywhere else:

```bash
source cdse_credentials.sh
python scripts/download_currents.py
python scripts/backtrack_sites.py --depth-m 15
```

## Step 5: cut tiles

For each site and each clear overpass, writes a `(17, 42, 42)` array: 16 OLCI
bands plus SST, normalised for Granite. Two versions are cut from the same scene:

- `fixed`: centred on the sampling position, as in the Florida project
- `advected`: centred on where the sampled water was at the scene's sensing time (step 4)

Cloud cover is checked here. Every candidate scene is tested at every position. A
tile must be at least 80% clear open ocean; if the tile centred on the position is
not, the nearest clear one within 20 km is used and its offset recorded
(`MAX_OFFSET_KM`, default 20; 0 for centred tiles only). A site whose closest
overpass is cloudy falls back to the next closest clear one. A site and position
with no clear scene gets no tile and is flagged in `site_tile_status.csv`.

Roughly one overpass in five is clear at a given site. To see what limits the
yield, and what a lower clear fraction or a different time window would give:

```bash
python scripts/cloud_report.py        # reads data/tile_log.csv; instant
```

Combinations already tested are not re-tested unless asked. After changing
`MAX_OFFSET_KM` or `MIN_VALID`, re-test the ones that failed:

```bash
sbatch --account=191001-364393 --export=ALL,POSITIONS=fixed,RECHECK="cloudy edge" cluster/download_tiles.sbatch
```

It reads the archives from step 3 when they are on disk, and otherwise downloads
just the files it needs. Re-running adds only what is missing, so it can be run
for `fixed` first and again for `advected` once step 4 is done.

```bash
sbatch --account=191001-364393 cluster/download_tiles.sbatch
sbatch --account=191001-364393 --export=ALL,POSITIONS=fixed cluster/download_tiles.sbatch   # without step 4
```

Outputs:

- `data/tiles/YYYY/MM/tile_<satellite>_<time>_<site>_<position>.npz`
- `data/tile_log.csv` outcome for every site, scene and position
- `data/manifests/biogoship_tile_manifest.csv` samples joined to tiles. `position`
  is `fixed` or `advected`; `is_best` marks the tile closest in time for each
  sample and position; `same_scene_as_best_fixed` marks the advected tile from the
  same overpass as the best fixed tile.
- `data/manifests/site_tile_status.csv` per site and position: counts of clear,
  cloudy and not-covered scenes, and a `flag` (`ok`, `all_cloudy`,
  `outside_all_scenes`, `cloudy_or_outside`, `no_position`).

## Step 5b: more scenes along the track, for sites without an advected tile

About one overpass in five is clear, so many sites have no clear tile within +/-3
days. For the advected position the window can be widened, because the tile
follows the water: this step takes each site that still has no clear advected
tile and looks for scenes covering the water's position on each further day, out
to `MAX_DAYS` (default 6) before and after sampling.

```bash
sbatch --account=191001-364393 cluster/extend_search.sbatch       # search; prints how much there is to download
sbatch --account=191001-364393 cluster/download_products.sbatch   # fetches only the new scenes
sbatch --account=191001-364393 cluster/download_tiles.sbatch      # tiles them, at the advected position only
```

The three can be repeated with a larger `MAX_DAYS` (up to the 7-day track
length); each round only searches the sites still missing. The fixed position is
not affected: it keeps to overpasses within the original window.

### Filling tiles that have no SST

A quarter of tiles have no SST from their paired orbit file (mostly 2018
Sentinel-3B scenes, for which no Sentinel-3B SST exists). This fills them from
the closest-in-time SLSTR overpass of the same spot, either satellite, daytime
passes first:

```bash
sbatch --account=191001-364393 --export=ALL,DRY_RUN=1 cluster/fill_missing_sst.sbatch   # how many, how much to fetch
sbatch --account=191001-364393 cluster/fill_missing_sst.sbatch                         # fill, then refresh manifest and raw features
```

Tiles are updated in place; `data/sst_fill_log.csv` records the source of each
fill, and the manifest gains `sst_source` (`paired`, `filled` or `none`).

## Step 6: Granite embeddings

Runs every clear tile, at both positions and for every clear overpass, through the
Granite Geospatial Ocean encoder and averages the output tokens: one 512-number
embedding per tile.

```bash
sbatch --account=191001-364393 cluster/cache_granite.sbatch   # once, needs internet: TerraTorch + model weights
sbatch --account=191001-364393 cluster/embed_tiles.sbatch     # GPU node, offline
```

Outputs in `data/embeddings/`:

- `tile_embeddings.npy` `(n_tiles, 512)` and `tile_embeddings.csv`, one row per tile in the same order
- `sample_embeddings.csv` one row per (sample, tile) with `embedding_row` pointing into the `.npy`;
  filter on `position` and `is_best` for one embedding per sample
- `granite_embeddings_bundle.zip` all of the above in one file, for copying off the cluster

### Checking the inputs are what Granite expects

```bash
sbatch --account=191001-364393 cluster/check_granite_inputs.sbatch
```

Compares the tile format with the model's own config (size, bands, order,
normalisation, positional embedding) and runs a sample of real tiles through
Granite's masked-autoencoder decoder under different gap-filling conventions.
See "Input audit" in [METHODS_RESULTS.md](METHODS_RESULTS.md).

## Step 7: does it work? A first CatBoost comparison

Until the NMF and KEGG tables exist, the in-situ measurements in the sample
manifest (temperature, phosphate, nitrate + nitrite) serve as targets. The
comparison uses only samples that have every feature set, one row per sample (the
best tile of each position), and cross-validates by spatial block or by whole
cruise.

```bash
# on the cluster (a minute, CPU): raw-channel summary of every tile, for the baseline
python scripts/pool_tile_features.py      # -> data/embeddings/tile_raw_features.csv

# anywhere with catboost, after copying data/embeddings/ across
python scripts/compare_feature_sets.py                # 5 folds of section x 5-degree blocks
python scripts/compare_feature_sets.py --cv section   # hold out one cruise at a time
```

Feature sets: `fixed` and `advected` (Granite embeddings), `raw_fixed` and
`raw_advected` (mean and s.d. of the 17 tile channels; present once
`tile_raw_features.csv` exists), and `metadata` (latitude, longitude, day of year).
Results go to `data/results/`. Later targets go in with
`--targets-csv table.csv --targets NMF1 NMF2 ...` (a CSV keyed by `sample_id`).

## More chemistry for the original cruises

```bash
sbatch --account=191001-364393 cluster/attach_cchdo.sbatch
```

Adds salinity, oxygen, nutrients, DIC, alkalinity and pH from the CCHDO bottle
files to each sample of AMT28, I07N, I09N 2016, P18 and C13.5/A13.5:
`data/manifests/biogoship_samples_cchdo.csv`. CTD samples are matched by station
number and depth, underway samples to the nearest cast (within 30 km and 12 h);
`match_method`, `distance_km` and `gap_hours` record how.

## Sequenced samples of the newer cruises (FAIRe-NOAA metadata)

The FAIRe-NOAA workbook lists every sequenced sample. The sites built from it are in
git (`data/faire/`; rebuild with `python scripts/build_faire_manifest.py
FAIRe-NOAA_uci-ess-biogoship.xlsx`, which needs openpyxl). Search and download:

```bash
sbatch --account=191001-364393 cluster/faire_search.sbatch
sbatch --account=191001-364393 --export=ALL,MANIFEST_DIR=data/faire/manifests cluster/download_products.sbatch
```

## Newer cruises (2022-2026)

For P02 (2022), A16N (2023), I05 (2023), A13.5 (2024), I08S (2024), I09N (2025) and
A16S (2026), sequencing runs are not (all) public yet, so candidate sampling
events are built from public hydrographic and bio-optical records:

```bash
sbatch --account=191001-364393 cluster/new_cruises.sbatch
```

- CCHDO bottle files (`*_hy1.csv`) and cruise summaries (`*su.txt`) for every leg
  (no login): positions, times, pressure and depth, temperature, salinity, oxygen,
  nitrate, phosphate and silicate.
- SeaBASS experiment BIO-GO-SHIP: biological sampling files (HPLC pigments; IFCB
  imaging on I09N 2025). Needs a free NASA Earthdata login in `cdse_credentials.sh`.
- Output in `data/new_cruises/`: `surface_candidates.csv` (events at or above 10 m:
  merged hydrographic bottles and biological samples, with the source of each
  timestamp and missing-data flags), `cruise_coverage.csv`, `cchdo_bottles.csv`,
  the downloaded source files, and `manifests/` for the Sentinel-3 steps. No row is
  assumed to be a metagenomic sample. A16S is catalogued but left out of
  satellite matching.

## Data sources and citation

- Bio-GO-SHIP metagenomes and amplicons: Larkin et al. 2021, *Scientific Data* 8, 107,
  [doi:10.1038/s41597-021-00889-9](https://doi.org/10.1038/s41597-021-00889-9);
  BioProject [PRJNA656268](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA656268).
- Curated sample metadata:
  [merenlab/public-marine-omics-metadata](https://github.com/merenlab/public-marine-omics-metadata).
- Sentinel-3 OLCI and SLSTR level-2 products: Copernicus Data Space Ecosystem.
- Surface currents: Copernicus Marine Service, MULTIOBS_GLO_PHY_MYNRT_015_003,
  [doi:10.48670/mds-00327](https://doi.org/10.48670/mds-00327).
- Particle tracking: [OceanParcels](https://oceanparcels.org) v3.
- Hydrographic bottle data and cruise summaries: CCHDO, https://cchdo.ucsd.edu.
- Bio-GO-SHIP biological sampling records: SeaBASS, experiment BIO-GO-SHIP,
  [doi:10.5067/SeaBASS/BIO-GO-SHIP/DATA001](https://doi.org/10.5067/SeaBASS/BIO-GO-SHIP/DATA001).
- The Sentinel-3 handling is carried over from
  [helloftroy/multimodal_eDNA](https://github.com/helloftroy/multimodal_eDNA).
