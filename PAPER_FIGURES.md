# Paper figures: order and legends

Order agreed 2026-11-30. Files are in `figures/output/`. How to regenerate each one is in FIGURES.md, and the numbers
are in RESULTS.md (entry given per figure).

| Figure | File | RESULTS.md |
|---|---|---|
| 1 | `c_prediction_split.png/pdf` | R63, R68, R71 |
| 2 | `ko_heatmap_inputs_main.png/pdf` (made with `--no-temp-block`) | R63, R71 |
| 3 | `module_predictability.png/pdf` | R63, R71 |
| 4 | `community_states.png/pdf` | R85, R86 |
| 5 (proposed) | `case_studies.png/pdf` | R83, R87, R89 |
| 6 (closing; or supplement) | `variance_budget_pair.png/pdf` | R71, R88 |
| S1 | `community_states_presence.png/pdf` | R86 |
| S2 | `hurdle_base.png/pdf` | R69, R70, R75 |
| S3 | `ko_carrier.png/pdf` | R78 |
| S4 | `ko_carrier_genus.png/pdf` | R79 |

The following are not in the set:
- `c_prediction` (b is per-cruise R², which misleads for flat cruises)
- `variance_budget` (single panel; it is panel a of Figure 5)
- `ko_composition` and `ko_composition_all` (superseded by Figure 4)

Shared methods, stated once in Methods:
- Every model holds out each cruise in turn (13 cruises, 1,215 satellite tiles).
- The ridge penalty is chosen by leave-one-cruise-out within the training cruises.
- Technical variance is removed from every target in-sample: sequencing platform (NovaSeq 6000 vs NovaSeq X cruise
  groups) plus a cubic spline of log10 read pairs sequenced per tile.
- "Granite PCs" are the first 32 principal components of the Granite embedding.

---

**Figure 1. The eukaryote : prokaryote balance is predictable from space.**
**a**, Observed against predicted log ratio of eukaryote-assigned to prokaryote-assigned KO reads, for 1,215 tiles.
Each read takes the domain of the reference gene it maps to. Predictions come from a ridge regression on 32 Granite
principal components, with each cruise held out in turn. Technical variance (sequencing platform and read pairs
sequenced) is removed from the observations. Colour shows the sequencing platform; the dashed line is 1:1.
R² = 0.52, pooled over all held-out predictions (51.9% of the non-technical variance).
**b**, Observed (grey points; black line) and predicted (blue line) log ratio against latitude. Lines are 41-tile
running means.
**c–e**, Each held-out cruise's mean squared error splits exactly into bias², a spread mismatch (SD_pred − SD_obs)²
and a pattern term 2·SD_pred·SD_obs·(1 − r).
- **c**, Level: mean of observed − predicted per cruise.
- **d**, Pattern: within-cruise correlation between observed and predicted.
- **e**, Within-cruise SD of the observed (grey) and predicted (blue) values.

Cruises are sorted by observed within-cruise SD. Markers: Granite PCs (filled circles); OLCI band means + SST (open
triangles); time and place (open squares: latitude, |latitude|, longitude, day of year). * NovaSeq 6000 cruises.

Findings shown in c–e:
- The model places 11 of 13 cruises within ±0.25, against an overall SD of 0.93. I05-2023 (+0.48) and GOMECC4
  (−0.56) are placed off.
- It follows the gradient where there is one: r is 0.44–0.90 for the six cruises with SD ≥ 0.8, and 0.70–0.90 for
  four of them.
- It misses the within-line pattern on flat, warm cruises: I09N 2016, I07N, GOMECC4, I09N-2025 and P02-2022
  (r −0.21 to 0.30).
- HLY2202-2022 is under-dispersed (predicted SD 0.36 vs 1.20 observed).

Per-cruise R² is not shown, because it is relative to the mean of the training cruises: flat cruises near the global
mean score low even when placed correctly.

**Figure 2. What the satellite predicts, gene by gene.**
Pooled held-out R² per KO (rows) from four inputs (columns):
- 32 Granite principal components (ridge)
- in-situ temperature (cubic spline)
- time and place (latitude, |latitude|, longitude, day of year; linear)
- raw satellite values (16 OLCI band means + SST, rank-normalised splines)

Right-hand numbers: R² of Granite PCs + temperature. Blocks:
- *Granite clearly better*: Granite R² > 0.3, at least 0.15 above temperature, and ahead in ≥ 10 of 13 cruises. The
  28 with the highest Granite R² are shown, of 37.
- *Both high, about equal*: both R² ≥ 0.6, differing by < 0.05. 14 shown of 33.
- *Improved by adding an ocean-model field*: adding one Copernicus GLORYS / PISCES field for the sampling day
  (spline) to the Granite PCs gains ≥ 0.05, reaches R² ≥ 0.3 and lowers the error in ≥ 10 of 13 cruises. KOs already
  shown above are excluded. The 16 largest gains of 103 such KOs are shown: urease and urea-transport genes with PISCES
  nitrate, and phosphate-transport genes with PISCES phosphate. In this block the second column is Granite PCs + the
  field, and the right-hand text gives the change. Random-noise and shuffled-field controls produce no such KOs.

Within blocks, rows are grouped by KEGG BRITE functional category. Colour: R² from ≤ 0 (pale) to 1 (dark).

**Figure 3. Which kinds of function are visible from space.**
Skill as a share of what is predictable. For each KO this is the held-out R² (Granite PCs) divided by its ceiling:
the share of its non-technical variance that is not within-tile variability. The median ceiling is 0.74; the 22 KOs
with ceilings below 0.1 are set to 0.1.
**a**, KEGG modules with ≥ 4 modelled KOs (172 modules). Each dot is a module's median over its KOs; dot size is the
number of KOs. Rows are KEGG module classes, ordered by the median over their modules (black tick); each class's best
module is named at the right.
**b**, KEGG BRITE level-B categories with ≥ 15 KOs, covering functions outside modules (transport, genetic
information processing, signalling). Median (filled) and interquartile range over KOs for Granite PCs, and median for
in-situ temperature (open).

The median module scores 0.17 with Granite PCs and 0.00 with temperature. The two categories at the top of b consist
mostly of eukaryotic genes (89–95% of their KOs are mostly eukaryotic by reads), whose abundance follows the
eukaryote : prokaryote balance; the next three are about half eukaryotic.

**Figure 4. Granite's skill for genes is carried by five community states.**
Community states come from non-negative matrix factorisation (NMF) of genus composition: 648 genera present in ≥ 50%
of libraries, plus "other". The input is square-root genus shares (Hellinger), with technical variance removed. Each
tile is a mixture of k states whose fractions sum to 1. NMF is fitted on the training cruises only, and each held-out
tile is projected onto the fitted states.
**a**, Abundance of core KOs (3,933, main model) and of patchy KOs where present (5,808 KOs present in 20–90% of
tiles), grouped by read domain (eukaryotic > 0.9 of a KO's reads mapped to eukaryotic reference genes, prokaryotic
≤ 0.1, otherwise mixed). Held-out R² as a share of the KO's ceiling; median and interquartile range. Three markers:
- Oracle (open circles): observed genus composition × gene content per genus, estimated on the training cruises.
- Route (light squares): state fractions predicted from Granite PCs (ridge), mapped linearly to the KO.
- Direct (filled diamonds): Granite PCs fitted to the KO directly.

Urease (ureAB, core) is shown in black. Its genus content explains little (oracle 0.10 of the ceiling), but it
follows the states (0.22) and Granite (0.32).
**b**, Route skill (median R² / ceiling over core KOs) against the number of community states k, for NMF states
(black) and principal-component axes of the same genus composition (grey); dashed line, Granite direct. Five NMF states
reach 0.190 of the ceiling, against 0.151 for Granite direct; more states add little or lose skill.
**c**, The five states, ordered warm to cold. For each:
- its name (the fourth is not yet named)
- held-out Granite R² of its fraction (0.37–0.88)
- its strongest Spearman correlation across tiles with in-situ temperature, |latitude|, nitrate + nitrite, phosphate or
  the eukaryotic share of genus reads
- its five key genera by excess share: share in the state minus the mean share in the other four, in %; bars scaled
  within each state

**d**, A13.5-2024, a held-out meridional section: observed and Granite-predicted fractions of the tropical-surface and
cold-productive states against latitude. Dots are tiles; lines are 2° bin means. Per-tile r is 0.94 and 0.97. This
section was chosen as the best-tracked long meridional line: r for these two states is 0.79–0.98 on the other long
meridional sections (A16N-2023, AMT28, P18) and lower on short or zonal ones.

**Figure 5. Case studies: what the satellite sees in gene content, and where it stops.**
**a**, Held-out R² from Granite PCs against in-situ temperature for 3,179 core prokaryotic KOs. Amino-acid and
nucleotide biosynthesis KOs are purple; circled are those Granite predicts clearly better than temperature (11 of the
37 such KOs; 14% of all KOs are biosynthesis, hypergeometric p = 0.008). Dashed line: 1:1.
**b**, Spearman correlation of those 11 KOs (dots) with each community-state fraction of Figure 4, against all other
prokaryotic KOs (median line, interquartile box). The biosynthesis genes follow the oligotrophic-gyre state
(ρ 0.44–0.75), which is only weakly tied to temperature.
**c**, Urease and urea-transport genes, and phosphate-regulon and transport genes: held-out R² from Granite PCs
(open) and with one modelled nutrient field for the sampling day added (filled; PISCES nitrate or phosphate, cubic
spline). Gains are 0.20–0.46, and the error drops in 8–12 of 13 held-out cruises.
**d**, Within-cruise rank correlation between in-situ phosphate (445 tiles, 10 cruises) and the part of each KO not
explained by species composition (observed species shares × gene content per species). Grey: all core prokaryotic
KOs. Pho-regulon (phoR, phoB, phoU, ompR) and pst genes fall with phosphate beyond composition (0.1–1.8th percentile);
phosphonate genes (phnC, phnD, phnE) do not.
**e**, Phycoerythrin : phycocyanin gene ratio (Synechococcus pigment type) against blue : green reflectance
log(443/560 nm), both ranked within cruise; 1,013 tiles. Line: decile means; band: interquartile range. The
chlorophyll band-ratio index correlates as strongly, so this tracks bluer, more oligotrophic water rather than light
colour alone.
**f**, Presence of patchy nitrogen-cycle genes (nitrogen fixation nifH, nifD; ammonia oxidation amoB, amoC; nitrate
assimilation nasA): within-cruise AUC of logistic models on depth + platform, in-situ temperature, raw satellite
values, or Granite PCs. Presence is only modestly predictable (AUC 0.58–0.70) and no better than temperature.

**Figure 6. Where the variance goes: individual genes against community states.**
Variance across 1,215 tiles, partitioned sequentially; bars run left to right and sum to 100%.
**a**, Centred log-ratio abundances of 3,933 KOs, summed over KOs.
**b**, The five community-state fractions of Figure 4, summed over states. Each sample is projected onto the five
states, then samples are averaged per tile.

Terms:
- **Explained:** held-out skill of the Granite PC ridge, fitted after removing technical variance.
- **Sequencing platform:** NovaSeq 6000 vs NovaSeq X cruise groups. This is an upper bound, because the groups also
  differ in year and region.
- **Sequencing depth:** cubic spline of log10 read pairs sequenced per tile. Platform and depth are fitted in-sample.
- **Other cruise offsets:** per-cruise means of the held-out residual.
- **Axes 1 and 2 (a only):** the two leading principal components of the within-cruise residual. Axis 1 separates
  eukaryote- from prokaryote-dominated samples; axis 2 loads on phototroph genes.
- **Within-tile variability:** variance between samples sharing a tile, from 305 same-tile sample pairs, scaled by the
  number of samples per tile. It cannot be predicted from a tile-level input.
- **Remaining:** within-cruise variation not accounted for above.

Granite explains 15.4% of gene variance but 50.6% of community-state variance. The within-tile floor shrinks from
27.0% to 4.0%: most of the unpredictable gene variance is sample-to-sample noise in individual genes, not in community
state.

---

**Supplementary Figure S1. Presence of patchy genes through the community states.**
As Figure 4a, for presence of the 5,808 patchy KOs (present in 20–90% of 1,111 tiles; ≥ 1 read per 10⁶ KO reads after
rarefaction). Within-cruise AUC (tile-weighted mean over held-out cruises; chance 0.5), median and interquartile
range, for:
- Oracle: observed genus composition × gene content.
- Route: Granite-predicted NMF state fractions, linear presence score.
- Direct: Granite PCs, logistic.

Median AUC by domain (oracle / route / direct): eukaryotic 0.75 / 0.64 / 0.64; mixed 0.72 / 0.63 / 0.62; prokaryotic
0.76 / 0.61 / 0.61.

**Supplementary Figure S2. Patchy and core genes: what Granite predicts depends on whether the gene is carried by
eukaryotes or prokaryotes.**
KOs are grouped by the share of their reads mapped to eukaryotic reference genes (eukaryotic > 0.9, prokaryotic ≤ 0.1,
otherwise mixed). Patchy KOs: 5,808 KOs present in 20–90% of 1,111 tiles (≥ 1 read per 10⁶ KO reads after
rarefaction). Core KOs: the 3,933 KOs of the main model. Depth is the number of read pairs sequenced.
**a**, Presence of patchy KOs: AUC within the held-out cruise (median, interquartile range) for logistic models on:
- sequencing depth + platform
- the Granite-predicted eukaryote : prokaryote read ratio + depth + platform
- Granite PCs + depth + platform

**b**, Abundance R² (Granite ridge, depth and platform removed) for core KOs (main model) and for patchy KOs where
present, scored separately; numbers are KO counts.
**c**, Per-KO presence AUC of patchy KOs, Granite + depth + platform against predicted ratio + depth + platform,
coloured by eukaryotic read share; dashed line, equal AUC. Labelled genes:
- nitrogen fixation: nifH, nifD, nifK
- ammonia oxidation: amoB
- nitrate assimilation: nasA
- phosphonate: phnJ

Eukaryotic KOs lie near the line (median gain 0.018); prokaryotic KOs lie above it (median gain 0.032; ≥ 0.05 for
39%).
**d**, Abundance R² against eukaryotic read share (tenths; line, median; band, interquartile range).
**e**, Patchy KOs: how often a KO is detected in each fifth of the tiles ranked by read pairs sequenced within their
cruise, as % above or below its average over all tiles. Shown for short, medium and long genes (thirds by mean
reference gene length within each domain; median over KOs).
**f**, Core KOs: within-cruise correlation between abundance (before depth and platform are removed) and read pairs
sequenced, by gene length (median, interquartile range).

All genes are detected more often with more sequencing. For prokaryotic genes the effect grows with gene length, and
in core prokaryotic KOs long genes gain share and short genes lose it, as expected from the 50% coverage filter on
mapped reads.

**Supplementary Figure S3. Each gene against its main carrier phylum.**
For each of 3,933 core KOs, the main carrier is the phylum holding most of its reads (cov50 per-taxon KO counts; GTDB
and NCBI synonyms merged; 22 carrier phyla; median share 0.65).
**a**, Held-out Granite R² of the KO against that of its carrier's abundance (both on the KO-CLR base). Diagonal ± 0.1
shaded; median and interquartile range per carrier with ≥ 30 KOs.
**b**, KO R² by carrier (boxes) with the carrier's own R² (diamonds).
**c**, KO R² − carrier R² against the R² of the KO's share within its carrier (binned medians).

Colour: carrier domain. Genes carried by a single phylum follow it (r = 0.69 for KOs with ≥ 90% of reads in one
phylum), most clearly in Cyanobacteria. Most KOs fall below the diagonal (2,175 of 3,933): the phylum is predictable,
but the gene's share within it is not.

**Supplementary Figure S4. Each gene against its main carrier genus.**
As S3, with carriers at genus level (107 carrier genera; panel b shows the 14 carrying the most KOs). At genus level
the main carrier holds a median 22% of a KO's reads (≥ 50% for 496 KOs), so most genes are spread across many genera.
EOF
echo ok