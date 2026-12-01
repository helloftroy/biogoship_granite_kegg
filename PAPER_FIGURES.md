# Paper figures: order and legends

Order agreed 2026-11-30, revised 2026-12-01 (legends for Figures 1–3 rewritten as prose, R101) (Figure 1 = gene by gene + function categories; the eukaryote : prokaryote
figure moved to the supplement). Files are in `figures/output/`, named by figure number. How to regenerate each one is
in FIGURES.md, and the numbers are in RESULTS.md (entry given per figure).

| Figure | File | Script | RESULTS.md |
|---|---|---|---|
| 1 | `fig1_function.png/pdf` | `figures/fig1_function.py` | R63, R71, R100, R101 |
| 2 | `fig2_community_states.png/pdf` | `scripts/nmf_figure.py` | R85, R86 |
| 3 | `fig3_case_studies.png/pdf` | `scripts/case_study_figure.py` | R83, R87, R89, R101 |
| 4 (in progress) | `fig4_external_datasets.png/pdf` | `scripts/joint_states_figure.py` | R93–R99 |
| 5 (closing; or supplement) | `fig5_variance_budget.png/pdf` | `scripts/variance_budget_nmf.py` | R71, R88 |
| S1a | `figS1a_gene_by_gene_full.png/pdf` | `figures/make_ko_heatmap.py --main --columns inputs --all-rows --name figS1a_gene_by_gene_full` | R63, R71, R100 |
| S1b | `figS1b_modules_categories.png/pdf` | `scripts/module_predictability.py` | R63, R71 |
| S2 | `figS2_euk_prok_ratio.png/pdf` | `scripts/main_model.py` | R63, R68, R71 |
| S3 | `figS3_states_presence.png/pdf` | `scripts/nmf_figure.py` | R86 |
| S4 | `figS4_patchy_genes.png/pdf` | `scripts/hurdle_base.py` | R69, R70, R75 |
| S5 | `figS5_carrier_phylum.png/pdf` | `scripts/ko_carrier.py` | R78 |
| S6 | `figS6_carrier_genus.png/pdf` | `scripts/ko_carrier.py` (genus level) | R79 |

Not in the set (moved to `figures/output/old/` or deleted): `c_prediction`, `variance_budget`, `ko_composition`,
`ko_composition_all`, `ko_heatmap_inputs_main` (replaced by Figure 1a and S1a).

Shared methods, stated once in Methods:
- Every model holds out each cruise in turn (13 cruises, 1,215 satellite tiles).
- The ridge penalty is chosen by leave-one-cruise-out within the training cruises.
- Technical variance is removed from every target in-sample: sequencing platform (NovaSeq 6000 vs NovaSeq X cruise
  groups) plus a cubic spline of log10 read pairs sequenced per tile.
- "Granite PCs" are the first 32 principal components of the Granite embedding.

---

**Figure 1. What the satellite predicts, gene by gene and by kind of function.**
(**a**) Held-out R² of KEGG orthologue (KO) abundance predicted from four inputs: the first 32 principal components of the Granite embedding (ridge regression), in-situ temperature (cubic spline), time and place (latitude, absolute latitude, longitude and day of year; linear), and raw satellite values (16 OLCI band means and sea-surface temperature, rank-normalised splines). Each of the 13 cruises is held out in turn (1,215 satellite tiles), and R² is pooled over all held-out predictions; technical variance (sequencing platform and depth) is removed from every KO beforehand. The right-hand column gives R² for Granite PCs and temperature combined. KOs fall into three blocks: those Granite predicts clearly better (Granite R² > 0.3, at least 0.15 above temperature and ahead in at least 10 of 13 held-out cruises; 37 KOs), those both predict well and about equally (both R² ≥ 0.6, differing by less than 0.05; 33 KOs), and those temperature predicts clearly better (temperature R² > 0.3, at least 0.1 above Granite and ahead in at least 9 cruises; 10 KOs). About 30% of each block is shown (12, 10 and 3 KOs), divided among KEGG BRITE function groups in proportion to the block's membership and chosen by R² within each group, with one member per gene family preferred; every KO is shown in Supplementary Figure S1a. (**b**) Skill by KEGG BRITE level-B category (categories with at least 15 KOs; KO counts in parentheses), expressed as held-out R² divided by the KO's ceiling, the share of its non-technical variance that is not sample-to-sample variability within a tile (median ceiling 0.74; ceilings below 0.1 are set to 0.1). Filled circles and bars give the median and interquartile range over KOs for Granite PCs, and open circles the median for in-situ temperature. The two top categories consist mostly of eukaryotic genes (89–95% of their KOs are mainly eukaryotic by reads), whose abundance follows the eukaryote : prokaryote balance (Supplementary Figure S2). KEGG modules are shown in Supplementary Figure S1b.

**Figure 2. Granite's skill for genes is carried by five community states.**
Community states were obtained by non-negative matrix factorisation (NMF) of genus composition (648 genera present in at least 50% of libraries, plus "other"; square-root shares with technical variance removed), so that each tile is a mixture of states whose fractions sum to one. NMF is fitted on the training cruises only and each held-out tile is projected onto the fitted states. (**a**) Held-out R² as a share of each KO's ceiling (median and interquartile range) for core KOs (the 3,933 KOs of the main model) and for patchy KOs where present (5,808 KOs present in 20–90% of tiles), grouped by read domain (eukaryotic when more than 90% of a KO's reads map to eukaryotic reference genes, prokaryotic when at most 10% do, mixed otherwise; KO counts below the axis). Open circles show an oracle that uses the observed genus composition multiplied by each genus's gene content, estimated on the training cruises; light squares show the route through the states, in which Granite PCs predict the five state fractions and these are mapped linearly to the KO; filled diamonds show Granite PCs fitted to the KO directly. Urease (ureAB, a core prokaryotic KO; black) is poorly explained by genus content (oracle 0.10 of its ceiling) yet follows the states (0.22) and Granite (0.32). (**b**) Route skill, the median R² as a share of the ceiling over all 3,933 core KOs, against the number of states k, for NMF states (black) and for principal-component axes of the same genus composition (grey); the dashed line marks Granite fitted directly. With five states the route reaches 0.190 of the ceiling, against 0.151 for Granite direct, and more states add little or lose skill. This median is lower than the eukaryotic values in a because 3,179 of the 3,933 core KOs are prokaryotic (route 0.17 of the ceiling, against 0.52 for eukaryotic and 0.22 for mixed KOs). (**c**) The five states, ordered from warm to cold. For each state the panel gives its name, the held-out Granite R² of its fraction (0.37–0.88), its strongest Spearman correlation across tiles with in-situ temperature, absolute latitude, nitrate + nitrite, phosphate or the eukaryotic share of genus reads, and its five most characteristic genera by excess share (the genus's share in the state minus its mean share in the other four, in %; bars scaled within each state). (**d**) Observed (solid) and Granite-predicted (dashed) fractions of the tropical-surface and cold-productive states along A13.5-2024, a meridional section held out from training; dots are tiles and lines are 2° latitude bin means. Per-tile r is 0.94 and 0.97. This section was chosen as the best-tracked long meridional line; on the other long meridional sections (A16N-2023, AMT28, P18) r for these two states is 0.79–0.98, and it is lower on short or zonal sections.

**Figure 3. Case studies: pigment and nutrient genes the satellite sees.**
(**a**) Synechococcus pigment type follows ocean colour. The ratio of phycoerythrin to phycocyanin gene reads is plotted against blue : green reflectance (443/560 nm), both ranked within each cruise, for 1,013 tiles with at least 20 reads on each side; the line gives decile means and the band the interquartile range. The within-cruise rank correlation is 0.48 and is positive in 12 of 13 cruises. A chlorophyll band-ratio index correlates as strongly, so the signal reflects bluer, more oligotrophic water rather than light colour alone. (**b**) Nutrient genes gain from a modelled nutrient field. For urease and urea-transport genes, and for phosphate-regulon and phosphate-transport genes, open circles give the held-out R² from Granite PCs and filled circles the R² after adding one PISCES field for the sampling day (nitrate or phosphate, cubic spline). Gains are 0.20–0.46, and the prediction error falls in 8–12 of 13 held-out cruises. (**c**) The phosphate regulon responds to phosphate beyond community composition. For each KO, the part of its abundance not explained by species composition (observed species shares multiplied by gene content per species) is correlated with in-situ phosphate within each cruise (445 tiles, 10 cruises). The grey histogram shows all 3,179 core prokaryotic KOs (median +0.02, 5th percentile −0.16). Pho-regulon genes (phoR, phoB, phoU, ompR; −0.25 to −0.34), pst transport genes (−0.22 to −0.29) and urease (ureAB, −0.25) fall with increasing phosphate, whereas the phosphonate genes phnC, phnD and phnE do not (+0.02, −0.09, −0.09).

**Figure 4. How well the community states transfer to other datasets.** (Panels a, b drafted; c, d to come.)
**a**, Share of each dataset captured by the eight joint community states, and the mean state composition per dataset
(grey: not captured). **b**, Sample locations. **c**, Technical differences between datasets (read depth and length,
filter fraction, GC; RESULTS.md R98, R99). **d**, Prediction skill against the number of local samples added
(RESULTS.md R94). Legend to be written with the final panels (RESULTS.md R95).

**Figure 5. Where the variance goes: individual genes against community states.**
Variance across 1,215 tiles, partitioned sequentially; bars run left to right and sum to 100%.
**a**, Centred log-ratio abundances of 3,933 KOs, summed over KOs.
**b**, The five community-state fractions of Figure 2, summed over states. Each sample is projected onto the five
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

**Supplementary Figure S1. What the satellite predicts, in full.**
**a**, Gene by gene: all KOs of the blocks of Figure 1a, plus a fourth block.
Pooled held-out R² per KO (rows) from four inputs (columns):
- 32 Granite principal components (ridge)
- in-situ temperature (cubic spline)
- time and place (latitude, |latitude|, longitude, day of year; linear)
- raw satellite values (16 OLCI band means + SST, rank-normalised splines)

Right-hand numbers: R² of Granite PCs + temperature. Blocks:
- *Granite clearly better*: Granite R² > 0.3, at least 0.15 above temperature, and ahead in ≥ 10 of 13 cruises. All 37
  shown.
- *Both high, about equal*: both R² ≥ 0.6, differing by < 0.05. All 33 shown.
- *Temperature clearly better*: temperature R² > 0.3, at least 0.1 above Granite, and ahead in ≥ 9 of 13
  cruises. All 10 shown.
- *Improved by adding an ocean-model field*: adding one Copernicus GLORYS / PISCES field for the sampling day
  (spline) to the Granite PCs gains ≥ 0.05, reaches R² ≥ 0.3 and lowers the error in ≥ 10 of 13 cruises. KOs already
  shown above are excluded. The 16 largest gains of 96 such KOs are shown: urease and urea-transport genes with PISCES
  nitrate, and phosphate-transport genes with PISCES phosphate. In this block the second column is Granite PCs + the
  field, and the right-hand text gives the change. Random-noise and shuffled-field controls produce no such KOs.

Within blocks, rows are grouped by KEGG BRITE functional category. Colour: R² from ≤ 0 (pale) to 1 (dark).

**b**, Which kinds of function are visible from space: skill as a share of what is predictable. For each KO this is the
held-out R² (Granite PCs) divided by its ceiling: the share of its non-technical variance that is not within-tile variability. The median ceiling is 0.74; the 22 KOs
with ceilings below 0.1 are set to 0.1.
Upper part (labelled a in the file), KEGG modules with ≥ 4 modelled KOs (172 modules). Each dot is a module's median over its KOs; dot size is the
number of KOs. Rows are KEGG module classes, ordered by the median over their modules (black tick); each class's best
module is named at the right.
Lower part (labelled b in the file; also Figure 1b), KEGG BRITE level-B categories with ≥ 15 KOs, covering functions outside modules (transport, genetic
information processing, signalling). Median (filled) and interquartile range over KOs for Granite PCs, and median for
in-situ temperature (open).

The median module scores 0.17 with Granite PCs and 0.00 with temperature. The two categories at the top of the lower part consist
mostly of eukaryotic genes (89–95% of their KOs are mostly eukaryotic by reads), whose abundance follows the
eukaryote : prokaryote balance; the next three are about half eukaryotic.

**Supplementary Figure S2. The eukaryote : prokaryote balance is predictable from space.**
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

**Supplementary Figure S3. Presence of patchy genes through the community states.**
As Figure 2a, for presence of the 5,808 patchy KOs (present in 20–90% of 1,111 tiles; ≥ 1 read per 10⁶ KO reads after
rarefaction). Within-cruise AUC (tile-weighted mean over held-out cruises; chance 0.5), median and interquartile
range, for:
- Oracle: observed genus composition × gene content.
- Route: Granite-predicted NMF state fractions, linear presence score.
- Direct: Granite PCs, logistic.

Median AUC by domain (oracle / route / direct): eukaryotic 0.75 / 0.64 / 0.64; mixed 0.72 / 0.63 / 0.62; prokaryotic
0.76 / 0.61 / 0.61.

**Supplementary Figure S4. Patchy and core genes: what Granite predicts depends on whether the gene is carried by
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

**Supplementary Figure S5. Each gene against its main carrier phylum.**
For each of 3,933 core KOs, the main carrier is the phylum holding most of its reads (cov50 per-taxon KO counts; GTDB
and NCBI synonyms merged; 22 carrier phyla; median share 0.65).
**a**, Held-out Granite R² of the KO against that of its carrier's abundance (both on the KO-CLR base). Diagonal ± 0.1
shaded; median and interquartile range per carrier with ≥ 30 KOs.
**b**, KO R² by carrier (boxes) with the carrier's own R² (diamonds).
**c**, KO R² − carrier R² against the R² of the KO's share within its carrier (binned medians).

Colour: carrier domain. Genes carried by a single phylum follow it (r = 0.69 for KOs with ≥ 90% of reads in one
phylum), most clearly in Cyanobacteria. Most KOs fall below the diagonal (2,175 of 3,933): the phylum is predictable,
but the gene's share within it is not.

**Supplementary Figure S6. Each gene against its main carrier genus.**
As S5, with carriers at genus level (107 carrier genera; panel b shows the 14 carrying the most KOs). At genus level
the main carrier holds a median 22% of a KO's reads (≥ 50% for 496 KOs), so most genes are spread across many genera.
