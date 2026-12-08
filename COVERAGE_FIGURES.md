# Coverage project figures (next paper)

Figures of the coverage project (COVERAGE_PROJECT.md), kept apart from the current paper's FIGURES.md. Conventions as
there: Arial, no titles in the image, caption here. Run with `~/miniforge3/bin/python3`; outputs in `figures/output/`.

## X10 coverage: where Bio-GO-SHIP leaves the ocean far in Granite space, and how far a season moves it

- Output: `figures/output/x10_coverage.png`, `.pdf`
- Script: `scripts/x10_coverage_figure.py`
- Inputs: `data/results/coverage_reference/distance_x10_ostia/{tiles.csv, calibration.csv}` (from
  `BGS_SST=ostia scripts/coverage_distance.py`) and `data/results/coverage_reference/season_distance_x10_ostia/{curve.csv,
  bands.csv, crossing.csv}` (from `BGS_SST=ostia scripts/season_distance.py`); X10 tiles in
  `data/external/seasonal_reference/` (CLUSTER.md X10).
- Results: RESULTS.md R116 (method), R118 (season panel), R120 (all 25,214 tiles, current version).
- Regenerate: `BGS_SST=ostia OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/coverage_distance.py`;
  `BGS_SST=ostia OMP_NUM_THREADS=4 ~/miniforge3/bin/python3 scripts/season_distance.py`;
  `~/miniforge3/bin/python3 scripts/x10_coverage_figure.py`.

**Caption.** Granite distance from Bio-GO-SHIP across a seasonal, cloud-free reference sample of the ocean. Distance d is
the mean distance in Granite space (32 principal components fitted on the reference tiles) to the 5 nearest Bio-GO-SHIP
tiles; for Bio-GO-SHIP tiles it is measured to the other cruises only, and the 90th percentile of those held-out
distances (p90 = 11.56) marks "farther than 90% of Bio-GO-SHIP tiles are from cruises they were not part of".
**a**, Share of the 25,214 reference tiles (650 anchors × 12 points × 4 seasons, 2019–2024, all-OSTIA SST) beyond p90,
per 5° cell with at least 5 tiles (836 cells). Black dots: the 1,215 Bio-GO-SHIP training tiles of the 16 cruises.
**b**, The same share by distance to the coast (Natural Earth 10 m), with 95% Wilson intervals; dashed line, 0.10 (the
Bio-GO-SHIP share by construction). **c**, Granite distance against community-state error (sum of squared errors over
the 8 joint NMF states): Bio-GO-SHIP tiles predicted with their cruise held out (grey) and the external sets predicted by
the Bio-GO-SHIP model alone (colours; no few-shot correction); black line, expected error, an isotonic fit of log error
on d over the held-out Bio-GO-SHIP tiles, held flat beyond their range; dashed line, p90. **d**, Median Granite distance
between reference tiles imaged on the same day, against their separation (blue; 95% bootstrap interval over anchors), with
the median distance between the same point in another season (orange band) and the same point in the same season on
another clear day (grey band); dotted lines mark where each band meets the curve: one season moves a point as far as
~810 km of same-day travel, and two clear days of the same season already differ by as much as ~390 km.
