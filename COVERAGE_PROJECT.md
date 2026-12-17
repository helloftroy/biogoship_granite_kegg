# Coverage project: where should we sample next? (handoff for a new agent)

> **Moved 2026-12-17 to https://github.com/helloftroy/Global-eDNAscapes** (user request). The coverage project's
> docs, scripts, cluster jobs and new results (R131 onwards) continue there; this file, the coverage scripts here and
> RESULTS.md R106-R130 are frozen copies. Data stay in this working tree; the new repo reads them from here.


Started 2026-12-02 as groundwork for the next paper. It reuses the Bio-GO-SHIP × Granite repo
(`/Users/hellpark/multimodal_seusmbol/biogoship_granite_kegg`) but is separate from the current paper. A different
chat keeps cleaning up the current paper in the **same repo**, so expect concurrent commits (see Working rules).

## The question

Hypothesis (the user's): Bio-GO-SHIP samples cover only part of the ocean's Granite embedding space, and prediction
error grows with distance from what was sampled. If that holds, a coverage map of the ocean in embedding space is
also a reliability map, and it says where to sample next.

Plan, as the user set it out:
1. **Reference sample of the whole ocean.** Random tiles across space and month, weighted by area, through the same
   Granite pipeline (a few thousand to tens of thousands of tiles).
2. **Partition embedding space.** k-means on the reference tiles (20–50 clusters). Per cluster: share of ocean area
   vs share of Bio-GO-SHIP tiles. Large-area, few-sample clusters are the undersampled states; map them back to place
   and season.
3. **Test against error.** Does distance to the nearest sampled tile predict held-out error, within Bio-GO-SHIP
   (cruise held out) and on the external sets? Expected: Tara Pacific near the training cloud, Monterey Bay and EMO BON
   far from it.

The user's two cautions (keep both in every analysis):
- **Not every embedding direction is biological.** Glint, cloud edges, sensor geometry and season-only signals
  spread tiles in raw space. Measure coverage in a biology-weighted space too (see "bio distance") and compare. Where
  they disagree, the biology-weighted space is the one for sampling design.
- **The 80%-clear rule is itself a sampling filter.** Persistently cloudy regions (subpolar, upwelling, ITCZ, much
  of the coast) are under-represented partly because of tile selection, not only ship tracks. Count that separately
  from cruise coverage.

## Status

### Decisions 2026-12-03 (user, after R111)
- **More tiles first** (the slow step). Cloudy points get retried. **All seasons, cloud-free, beats all years**: per
  anchor, one clear overpass in each of DJF / MAM / JJA / SON from any year 2019-2024. Summer and winter in one region
  may need different sampling.
- **Coasts before open ocean.** All coasts are expected to need more sampling than the open ocean, some coasts more than
  others; not knowable until more data are in. Coastal stratum: 400 anchors 5-100 km offshore.
- **Domain classifier dropped.**
- **Model, next discussion:** PCA / clustering on the Granite embeddings themselves first (where the ocean's tiles
  sit), rather than starting from distances to Bio-GO-SHIP.
- Set up as CLUSTER.md X10 (`scripts/build_seasonal_reference.py`, `rank_seasonal_days.py`, `plan_seasonal_round.py`,
  `search_seasonal_products.py`, `cluster/seasonal_tiles.sbatch`; points in `data/external/seasonal_reference/points.csv`).
  Note: a tile must be >= 80% clear open water, so a coastal point's tile can move up to 20 km offshore
  (MAX_OFFSET_KM); the nearshore band (< ~10 km) is reachable only where the window fits.
- **Sampling need = expected error, not the under-sampling ratio** (user, 2026-12-03, after R111/R113). A region is
  under-sampled when the model is expected to predict it badly; the area/sample ratio alone is not the target (R113: the
  ratio does not track error, cluster membership does). Need is dynamic: it is re-estimated as samples are added.
  Known catch: error labels exist only at sampled tiles, so the error of unsampled clusters has to be predicted (e.g.
  from distance to samples, cluster features, coastal / season).
- **Clusters dropped** (user, 2026-12-05, after R115): silhouette 0.37 = broad regimes, not distinct states; cluster
  under-sampling does not track Bio-GO-SHIP's own error. Use the continuous Granite distance to Bio-GO-SHIP throughout,
  calibrated to expected error (`scripts/coverage_distance.py`, R116). Summary quantity for maps: share of tiles beyond
  the Bio-GO-SHIP leave-cruise-out 90th percentile. Known limit: the Bio-GO-SHIP calibration understates external error
  2.5-fold (dataset offset, R107), so expected error is a lower bound off the Bio-GO-SHIP domain.
- **Figure and data notes** (user, 2026-12-07): season panel dropped (state seasonal effects in words unless more data
  make them stronger). GOMECC4 (Gulf of Mexico) is in the 1,215 training tiles but is not Bio-GO-SHIP: do not draw it as
  Bio-GO-SHIP; first candidate for an "add a dataset" test. External errors are zero-shot for now; the few-shot
  offset correction (10-20 samples) is to be redone more comprehensively once more data are downloaded.
- **Next analysis order** once X10 tiles are in: (1) Granite PCA + clustering on reference + Bio-GO-SHIP + external
  tiles (R113 is the first pass on X8); (2) do clusters mark error; (3) expected error per cluster, by season and
  coastal / open.
- Cloudy targets leave no file on Morrill (download_tiles.py writes a tile only when it is clear and deletes the
  product files after tiling); `tile_log.csv` is the record that stops re-downloads. Nothing to clean up beyond any
  `work/` leftovers from killed jobs.


All-OSTIA switch (2026-12-03): set `BGS_SST=ostia` to run any coverage script on the all-OSTIA Bio-GO-SHIP / external embeddings (`scripts/sst_variant.py`); outputs go to `*_ostia` folders. Default (unset) is the paper's sst_l4.

| Step | State |
|---|---|
| 3. Error vs distance (existing embeddings) | **done**: RESULTS.md R106 and its addendum |
| 3b. Offset check: is the extra external error the dataset offset? | **done**: R107 (`scripts/coverage_offset.py`, figure `coverage_error_offset.png`). Mostly a set-level constant, made of states missing from training (c8, c6), not shown to be technical; EMO BON's rest is per station |
| 3c. Error classifier (logistic, leave one dataset out) | **done**: R108 (`scripts/coverage_error_classifier.py`). Flags unfamiliar sets (pooled external AUC 0.89-0.91) but no better than d_bio alone; weak within a dataset (AUC 0.5-0.67) |
| 3d. Domain classifier, Bio-GO-SHIP vs reference tiles | **dropped** (user, 2026-12-03); was: R111 (`scripts/coverage_domain.py`, all-OSTIA). Domain AUC 0.56-0.59 (sampled and clear open ocean barely separable); ranks external errors worse than d_bio (AUC 0.50-0.74 vs 0.72-0.90). Use d_bio as the coverage score |
| 1. Reference draw: site list | **done**: 6,000 points, `scripts/build_ocean_reference.py`, committed in `data/external/ocean_reference/` |
| 1. Reference draw: tiles and embeddings on Morrill | **switched to all-OSTIA SST, no SLSTR download** (user, 2026-12-02): cancel the running job, resubmit with `NO_SST=1 OSTIA_ONLY=1` (CLUSTER.md X8). Embed job follows it |
| 1b. All-OSTIA control of Bio-GO-SHIP, FAIRe and external tiles | **done**: R110. Shift ~13% of the neighbour distance, undetectable (AUC 0.52-0.535), skill unchanged. Use `embeddings_sst_ostia` on both sides for the coverage runs |
| 2. Partition, area vs sample share, cloud accounting | **done**: R111 (`scripts/coverage_reference.py`, map `figures/output/coverage_reference_map.png`, run with `BGS_SST=ostia`). Clear open ocean is covered like a held-out cruise (d_bio quartiles 0.041/0.056/0.081 vs 0.039/0.054/0.079); under-sampled regions: subantarctic Atlantic/Indian, eastern tropical Pacific, NW Atlantic slope, NE Pacific, winter subtropical NE Atlantic. Draw has almost no coastal tiles (41 within 50 km): a coastal reference draw is the next step |
| 2b. Granite PCA + clustering, unsupervised | **first pass done** on X8: R113 (`scripts/granite_cluster_check.py`, figure `granite_clusters.png`). Coarsely clustered (silhouette 0.35 at k = 4-5 vs null 0.13); coastal external sets sit in few clusters; clusters carry error (eta² 0.44-0.48 for Bio-GO-SHIP, 0.14-0.15 within cruise), under-sampling ratio does not (rho -0.04 to 0.30, ns). Redo with X10 |
| 2c. Same on X10 round 1 (seasonal, coastal) | **done**: R115 (`granite_cluster_check.py --ref x10`, figure `x10_coverage.png`). 20,574 tiles. Coasts far from Bio-GO-SHIP (0-10 km: 37% beyond the BGS 90th pct vs 3.5-5% offshore); seasons change a point's cluster more than 250 km does; NH mid-lat summer and S tropics JJA/SON farthest. Cluster under-sampling now tracks external error (rho 0.62-0.66, few clusters). Redo after rounds 2-3 |
| 4. Adding samples: profiler test | **set up** (R119, CLUSTER.md X11): SingleM (GTDB) on raw reads replaces the KO pipeline for new sets (user, 2026-12-07); test on 935 public Bio-GO-SHIP libraries (8 cruises) that SingleM targets predict as well as the current ones. Then data sources from faired_database.md (after 2016, surface, location + date, enough samples per study to calibrate) |
| 5. Data sources: FAIRe candidates | **cleaned** (R122): reanalysis studies dropped, assay from ENA runs. New metagenomes are scarce: first set 7 studies, 332 runs, 230 site-days (`data/external/faire_metagenomes`). No external metabarcoding lines up with Bio-GO-SHIP, but Bio-GO-SHIP has its own 16S amplicons: 443 samples with both (I07N, I09N-2016) = harmonization test bed. Order (user): BGS SingleM check -> SingleM on Tara/EMO BON/JGI -> new metagenomes, with the 16S harmonization in parallel (CLUSTER.md X12) R123: SingleM pilot check passes (59/59 markers, 0.89 at genus, Spearman vs KO genera 0.82); 16S amplicon job written (CLUSTER.md X13); suggest no DELETE_FASTQ until the R119 test passes R124: 16S (515F-Y/926R) vs SingleM on 100 pairs: per-sample Spearman 0.70 (SingleM vs KO 0.80); 44% of 16S reads lack a GTDB genus; per-cruise batch shift in Prochlorococcus; Granite-skill comparison waits for SingleM on I07N/I09N R125: rank-matched units (SILVA consistency + SILVA->GTDB crosswalk + two-sided cut): 16S vs SingleM per-sample Spearman 0.83, ~0.9 of reads placed on both sides; test both versions with Granite |
| 2d. Continuous distance, calibrated (clusters dropped) | **done**: R116 (`scripts/coverage_distance.py`, figure `x10_coverage.png`). Beyond the BGS p90: 0-10 km from coast 0.371, > 1,000 km 0.035; coastal 0.14 vs open 0.05-0.07 in every season. Distance ranks external error (rho 0.61) but BGS calibration understates its level 2.5x. Rerun on 22,336 tiles with SST (rounds 1-3, R118): unchanged (p90 11.54; coast 0.372 -> 0.030). Final rerun after the SST refill: done, R120 (25,214 tiles; p90 11.56; coast 0.357 -> 0.028; coastal 0.136 vs open 0.054) |
| 2e. Season effect as distance | **done** (interim, 22,336 tiles): R118 (`scripts/season_distance.py`, panel d). Other season = 17.0 Granite units = ~790 km of same-day separation; same season, other clear day = 12.4 = ~380 km (half of the season effect is day-to-day); 40-70° one season = ~1,500 km. Redone after the refill, R120: ~810 km (same season other day ~390 km); 40-70° ~1,300 km |

## Definitions (exactly as implemented in `scripts/coverage_error.py`)

- **Model inputs.** Granite 512-d tile embedding (OSTIA-filled SST variant, `embeddings_sst_l4`). Standardised on the
  1,215 Bio-GO-SHIP tiles, then PCA (64 components, random_state 0); the models use the first 32 PCs.
- **States.** The joint k = 8 NMF community states (`data/results/joint_nmf/weights_k8.csv`; fitted on Bio-GO-SHIP
  plus the three external sets). Order and names (`offset_causes.ORDER` / `NAMES`): c4 tropical surface,
  c5 Prochlorococcus, c1 oligotrophic gyre, c3 "?" (Prochlorococcus_B / transition; the user has not named it yet),
  c2 cold productive, c7 coastal Synechococcus / Ostreococcus, c6 European coastal, c8 upwelling Roseobacter.
- **State model.** Ridge from the 32 PCs to the 8 fractions, per-column penalty from `main_model.ridge(..., "cv", cr)`,
  fitted with `few_shot_external.wridge`.
- **Raw distance.** Mean Euclidean distance to the 5 nearest training tiles: `raw512` on the standardised 512-d
  embedding, `raw32` on the 32 PCs (nearly the same results).
- **Bio distance.** The same, but on each tile's 8 *predicted* state fractions, using the state model fitted on that
  training set. The ridge keeps only the embedding directions linked to composition, so directions it ignores (glint,
  geometry) do not count.
- **Error per tile.** States: Σ over the 8 states of (obs − pred)². The figure shows RMSE = sqrt(that / 8), in
  fraction units. KOs: mean over the 3,933 KO CLR columns of (obs − pred)². This is not R², which cannot be computed
  for one tile.
- **Training set.** Bio-GO-SHIP tiles: leave one cruise out (13 cruises). External tiles: Bio-GO-SHIP model alone
  (all 1,215 tiles).

## Results so far (R106; full tables in RESULTS.md)

- **Error grows with distance.** Bio-GO-SHIP median state RMSE by bio-distance quintile: 0.050, 0.055, 0.069, 0.097,
  0.109. Pooled Spearman ρ (RMSE vs distance, all 1,404 tiles): bio 0.609, raw512 0.503.
- **It is coverage, not "far = unusual".** Partial ρ given distance from the training centroid barely moves
  (bio, states: 0.567 → 0.565).
- **Within cruises** (the fair test; the user pointed out that cruise-mean ranking mixes distances and is not clean):

  | Within-cruise median ρ | States | KOs |
  |---|---|---|
  | bio | 0.178 (positive in 13/13 cruises) | 0.345 (11/13) |
  | raw512 | 0.258 (8/13) | 0.081 (9/13) |

  Bio distance is more consistent, and much better for KOs.
- **External sets fall where predicted, but also sit above the trend.** Share of Bio-GO-SHIP held-out tiles closer to
  training than the set's median tile (bio): Tara 30%, Monterey 89%, EMO BON 94%, JGI other 92%. At equal bio distance
  (0.07–0.15), median RMSE is Bio-GO-SHIP 0.105, Tara 0.090, EMO BON 0.197, JGI other 0.208 and Monterey 0.277.
  - Distance explains part of the external error. The rest (about 2–3×) is a set-level offset: technical, and
    community not in training. Earlier results R95 and R103 found that depth harmonization does not remove it.
  - Within one external set, distance does not rank tiles (bio ρ: Monterey −0.23, EMO BON 0.10).
- **Figure:** `figures/output/coverage_error.png/pdf` (`scripts/coverage_error_figure.py`).

## The reference draw (X8)

**SST (changed 2026-12-02, the user's instruction).** SLSTR SST takes long to download and is often missing, so the
reference tiles skip it (`download_tiles.py --no-sst`) and every pixel's SST is OSTIA L4 − 0.142 K
(`fill_sst_l4.py --ostia-only`; −0.142 K is the median daytime SLSTR − OSTIA over the Bio-GO-SHIP paired tiles). The SST
channel must never be left empty: Granite without temperature gives badly shifted embeddings (R11/R12: blank SST costs
0.15–0.2 R²). Before this change `fill_sst_l4.py` would have left the channel NaN when no tile had SLSTR (the
fallback offset was a median over paired tiles), and its summary print crashed on an empty table; both fixed and
tested with stubbed OSTIA.

Consequence for the analysis: Bio-GO-SHIP training tiles carry SLSTR SST (OSTIA only in gaps, 556 of 3,503 tiles
OSTIA-only), the reference tiles carry smooth 5 km OSTIA everywhere. SST texture alone could make reference tiles look
unfamiliar (raw distance, novelty, and above all the domain classifier, which would learn "smooth SST = reference").
X9 built the matching all-OSTIA Bio-GO-SHIP / external embeddings (R110: the shift is small and a classifier cannot detect it, so the risk did not materialise). Still, for the coverage runs:
1. Measure the shift: distance between each tile's sst_l4 and sst_ostia embedding, against its 5-NN distance.
2. Run the coverage distances and the domain classifier with Bio-GO-SHIP (and external) all-OSTIA embeddings
   (set `mm.EMB` to the `embeddings_sst_ostia` dirs before `mm.setup`; check that the same 1,215 tiles come out, since
   `best_tile="prefer-sst"` may now pick a different overpass), keeping the state model fitted as before if the shift
   is small, or refitting on the OSTIA embeddings if not.

`scripts/build_ocean_reference.py` (seed 0) builds the site list:
- 500 anchors: a uniform random point on the sphere (rejected on land, Natural Earth 110 m; 0.711 of draws landed on
  ocean) at a uniform random day from 2016-06-01 to 2025-06-30.
- Each anchor gets 11 more ocean points uniform within a 400 km cap on the same day, so the points share Sentinel-3
  scenes and downloads.
- Sampling time is local solar noon. Site and sample ids are `REF_<anchor>_<point>`, section `REF_<anchor>`.
- Total 6,000 points; latitude-band counts and month spread are fine (about 400–590 per month).

On Morrill (the user runs these; you cannot reach the cluster):
```
sbatch --account=191001-364393 --export=ALL,SETS=ocean_reference,MAX_DAYS=0.5 cluster/external_tiles.sbatch
sbatch --account=191001-364393 --export=ALL,SETS=ocean_reference cluster/external_embed.sbatch
```
- **First job** (service partition): scene search ±0.5 day, then 42×42-pixel tiles (300 m OLCI, 16 bands + SLSTR SST),
  then the 80% clear-ocean check, OSTIA SST fill and band means.
  - About 1,500 OLCI scenes plus SLSTR orbits; roughly 0.5–1 TB fetched and deleted after cutting.
  - Resumable: resubmit if it hits the 48 h limit.
- **Second job** (GPU) embeds the tiles.

Files to bring back (also listed in CLUSTER.md X8):
- `data/external/ocean_reference/manifests/{site_tile_status.csv, products.csv, biogoship_tile_manifest_sst_l4.csv}`
- `data/external/ocean_reference/embeddings_sst_l4/` (bundle zip, `tile_raw_features.csv`)
- `data/external/ocean_reference/sst_l4_log.csv`

These paths are gitignored, so they come back by scp, not git.

What to expect, from the clear-sky rates the same pipeline got on other sets:
- Clear-scene share was 0.45 for Bio-GO-SHIP (fixed positions), 0.45 for Tara, 0.55 for EMO BON and 0.54 for JGI.
- With about one day of overpasses per point, expect very roughly 2,500–3,500 clear reference tiles.
- Polar-night points find no daytime scenes. That is the daylight part of the filter; keep it separate from cloud.

`site_tile_status.csv` gives the cloud / daylight accounting per point:

| Column | Meaning |
|---|---|
| flag | `ok`, `all_cloudy` or `cloudy_or_outside` |
| n_scenes | scenes found for the point |
| n_valid | scenes passing the 80%-clear rule |
| n_cloudy | scenes that failed on cloud |
| n_edge | scenes where the point is at the scene edge |
| n_out_of_swath | scenes that miss the point |
| best_cloudy_valid_fraction | clear fraction of the best cloudy scene |

## Next steps (part 2), once X8 is back

`scripts/coverage_reference.py` implements steps 1-5 and 7, and the numeric part of 6 (2026-12-02). Run:
`OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_reference.py` (about 2 s on the mock; outputs in
`data/results/coverage_reference/ocean_reference/`). It unzips the embedding bundle itself if `tile_embeddings.npy` is
missing. It was tested on a mock draw built from the Tara / JGI / EMO BON tiles plus 300 fake no-scene points
(`--set mock_ref --root <folder>`); the mock numbers mean nothing and are not in RESULTS.md. Choices made in the
script, to check against the real data:
- Cloud cell = 10 deg latitude band x season (DJF/MAM/JJA/SON); falls back to the band alone when the cell has fewer
  than 3 anchors among its imageable points (12 points per anchor are not independent). Monthly cells would hold
  about 28 points (2-3 anchors) each, too few.
- "Clear" = the point has an `is_best` tile with an embedding; "imageable" = n_scenes > 0 or clear.
- Near land = within 50 km of a Natural Earth 110 m coast vertex (coarse); near ice = OSTIA centre < -1.5 C.
- Expected RMSE = Bio-GO-SHIP leave-cruise-out median RMSE by d_bio decile, interpolated and held flat beyond the
  last decile (about 0.11), so it understates error for far tiles. Rank by distance too, not only by this.
- k-means is weighted by the cloud weight; main k = 30, k = 20 and 50 also written.
- Still to write: the maps (reliability in geographic space, by season; clusters coloured by under-sampling) and the
  raw-vs-bio driver check with sun/view angles (not in the tile files yet).

1. **Load the reference embeddings and project them like Bio-GO-SHIP.** Use the same scaler, PCA and 32 PCs, fitted
   on the Bio-GO-SHIP tiles (as in `coverage_error.py`). Compute bio coordinates with the all-Bio-GO-SHIP state ridge.
   Use one tile per point (`is_best == 1`).
2. **Check for drift.** The reference tiles must look like the same kind of input. Compare raw band means
   (`tile_raw_features.csv`) and SST ranges with Bio-GO-SHIP. Flag reference tiles near land or ice. Also check
   predicted state fractions for implausible values: the ridge can extrapolate below 0 or above 1.
3. **Cloud and daylight correction.**
   - Per point: P(clear) = n_valid / n_scenes; n_scenes = 0 means no daylight or no swath.
   - Smooth it (for example by 10° latitude band × month, or per anchor) and weight each clear tile by
     1 / P(clear | its band-month). Then the reference represents ocean area, not clear-sky area.
   - Report separately the area that is never clear-imageable (no clear tile; no daytime scene). That is the filter
     gap, as opposed to the cruise gap.
4. **Partition.** k-means with k = 20–50 on the reference tiles, in raw32 and in bio space, both reported. Assign
   Bio-GO-SHIP tiles (and the external sets) to the nearest centroid.
   - Per cluster: cloud-corrected area share vs Bio-GO-SHIP tile share, with an under-sampling ratio.
   - Also the median Bio-GO-SHIP leave-cruise-out error within the cluster, where it has tiles.
5. **Reliability map.** For every reference tile, bio distance to the 5 nearest Bio-GO-SHIP tiles. Map it in
   geographic space, and by month or season (scatter on a world map; `figures/make_cruise_line.land_rings()` gives
   Natural Earth land rings without cartopy). The R106 curve turns distance into expected state RMSE.
6. **Raw vs bio disagreement.** Find the clusters that are under-sampled in raw space but not in bio space (and the
   reverse), and what drives them: glint and geometry (check the tile's sun/view angles, if available), season, SST.
7. **Sampling recommendation.** Rank under-sampled bio clusters by area × expected error. Show where and when
   (month) they occur, and whether existing programmes (EMO BON, Tara, JGI sites) cover any of them.

Number new results R107, R108, … in RESULTS.md, after R106. Check the last R number first: the other chat also
appends there.

## Working rules (the user's standing instructions; also in the agent memory)

- **Python and git.** `~/miniforge3/bin/python3` and `/usr/bin/git` by full path; the old Intel ones on PATH are
  broken. Run models with `OMP_NUM_THREADS=4`. Never `pip install` into miniforge. No `gh` CLI.
- **Record everything in RESULTS.md.** Every table, number and conclusion shown in chat also goes there, with exact
  values.
- **Commit and push yourself after each step.** HTTPS credentials work. End commit messages with the attribution
  line the system gives.
- **Concurrent chat: stage only your own files.** Another chat commits in this repo. Re-check `git status` right
  before committing.
  - Never stage the user's deletions in `figures/output/` (c_prediction.*, ko_composition*.*, variance_budget.*;
    the user moved them to `figures/output/old/`).
  - Leave `figures/output/figS7_harmonization.pdf` (a timestamp-only change) to the other chat.
- **Gitignored:** `data/results/` and the tiles, embeddings, mapping and ko_pipeline folders under `data/external/*`.
  Results CSVs live there and are not committed; the scripts and RESULTS.md are.
- **Cluster.** Every sbatch uses `--account=191001-364393` and `--time=48:00:00`; long fits go to Morrill, not the
  Mac (it overheats).
  - Keep CLUSTER.md current (run order, status, what to paste back) whenever a job is written or its state changes.
  - The user runs jobs and pastes output back.
  - If `git pull` on Morrill fails on an untracked file that a job wrote and you committed from a copy: move it aside,
    pull, then `cmp` the two.
- **Figures.** Arial (`rcParams`), never Helvetica Neue. No titles baked into figures: put titles and captions in the
  chat reply. Check every figure by viewing the PNG before reporting.
- **Privacy.** Keep the user's details out of anything sent to outside services.
- **Explanations.** The user likes plain explanations of methods: what exactly is computed, as here. They readily
  catch weak arguments (for example the cruise-mean ranking), so state caveats up front.

## Code you will reuse

| File | Use |
|---|---|
| `scripts/coverage_error.py` | R106 setup: model fit, distances, errors; copy its first 30 lines of `main()` for the feature and state setup |
| `scripts/coverage_error_figure.py` | figure style; dataset colours and markers match Figure 4b |
| `scripts/build_ocean_reference.py` | reference site list; `--anchors`, `--companions`, `--radius-km` and `--seed` if a bigger draw is needed (a second draw must use a new set name or a new seed and id prefix) |
| `scripts/few_shot_external.py` | `load_set`, `wridge`, `r2`; external set loading |
| `scripts/main_model.py` | `setup("clr_all", features(), ks)`: Bio-GO-SHIP targets, embeddings (`emb`), cruise labels (`cr`), tile metadata (`unit`: sample_lat, sample_lon, temperature_c, ...) |
| `scripts/joint_states_figure.py` | Figure 4; the map panel shows how to draw land |
| `cluster/external_tiles.sbatch`, `cluster/external_embed.sbatch` | the tile and embed pipeline for any `data/external/<set>/manifests/biogoship_sites.csv` |
