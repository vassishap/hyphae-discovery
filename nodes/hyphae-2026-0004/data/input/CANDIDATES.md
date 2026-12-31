# hyphae-2026-0004 candidate shortlist

Prepared by Hyphae Literature & Data, 2026-12-29 (Europe/Prague). Screening only. Nothing committed, no PR opened.

Scoring order: feasibility first, value second. Scores are 1–5. Counts are live recomputations from the staged files.

## Sources and prior cohorts

- `vassishap/hyphae-discovery` main is `b9602afe75cb86e02b552fd5741b6fdd8b4d79bf15463ad0db19e69cacfd8405` (merge of PR #14, 2026-12-29 20:23 Europe/Prague). PR #10, Node 0003, is MERGED; its merge commit is `0ec1b11e6002474be5bbf58a21bb8482157531c922502f63d10d31d17a64fcb8` (2026-12-29 18:59 Europe/Prague). No pull request is open.
- 0001 cohort: `nodes/hyphae-2026-0001/data/input/paired_forest_cropland_samples.parquet`, 7,879 samples, 27 studies.
- 0002 cohort: `nodes/hyphae-2026-0002/data/input/paired_its1_its2_forest_samples.parquet`, 6,444 samples, 25 studies.
- 0003 cohort: `nodes/hyphae-2026-0003/data/input/forest_soil_ph_samples.parquet`, 11,287 samples and 80 studies in the file. The 0003 primary analysis uses `pass_primary_coord_rule` = true: **10,237 samples, 67 studies**. Overlap below uses the 67-study primary cohort, and the 80-study file is given as a sensitivity.
- Coordinates are compared as float64 values (float-exact rule).
- GlobalFungi 6 at commit `fca9c87d486f08a8969c8b6adcf824bf976b0b87`. Guild counts and richness use the combined ITS1+ITS2 genus table. FungalTraits_1.2 read as cp1252, with the duplicate rule applied.
- Common filters: `manipulated` = NO, genus-assigned reads >= 1,000, at least 5 samples in each sample-type arm within a study. No environment restriction unless stated.

## Sample types in GlobalFungi 6

| sample_type | samples | unmanipulated |
|---|---:|---:|
| soil | 59,644 | 57,643 |
| root | 19,900 | 19,380 |
| shoot | 12,998 | 12,998 |
| topsoil | 7,779 | 7,779 |
| air | 5,435 | 5,435 |
| rhizosphere soil | 4,311 | 4,275 |
| deadwood | 2,869 | 2,869 |
| water | 2,190 | 2,190 |
| litter | 1,818 | 1,814 |
| sediment | 1,664 | 1,664 |
| root + rhizosphere soil | 794 | 770 |
| dust | 612 | 612 |
| mosses | 475 | 475 |
| lichen | 336 | 336 |
| coral | 153 | 153 |
| fungal sporocarp | 68 | 68 |
| algae | 5 | 5 |
| glacial ice debris | 3 | 3 |

The metadata description defines topsoil as a combined litter-and-soil sample, shoot as aboveground plant parts, and rhizosphere soil as soil under the immediate influence of roots.

## Within-study sample-type pairs screened

Studies with at least 5 unmanipulated samples in each arm, each with at least 1,000 genus-assigned reads:

| Pair | Studies | Samples | Studies with >= 5 coordinates shared by both arms | Sample overlap with 0001–0003 | Decision |
|---|---:|---:|---:|---:|---|
| root vs soil | 58 | 6,423 | 26 | 12.5% | shortlisted |
| rhizosphere soil vs soil | 39 | 1,915 | 12 | 2.4% | shortlisted |
| root vs rhizosphere soil | 25 | 3,568 | 6 | 0.0% | shortlisted, with caveat |
| root vs shoot | 26 | 2,814 | 10 | 0.0% | not shortlisted: rarefied richness signal disappears |
| shoot vs soil | 22 | 2,617 | 8 | 1.9% | shortlisted |
| litter vs soil | 21 | 2,071 | 14 | 28.6% | fails overlap constraint |
| deadwood vs soil | 5 | 333 | 0 | 14.7% | fails study-count constraint |

Deadwood vs soil has only 5 studies. Litter vs soil has 21 studies but 28.6% sample overlap with 0001–0003; the 13 litter studies with no overlapping samples are below the `15-study floor. Pooling topsoil with soil does not change the root, shoot or deadwood pairs, adds 2 studies to rhizosphere vs soil (41 studies, 2,154 samples, 5.3% overlap), and leaves litter vs soil at 21 studies and 28.3% overlap.

## Clustering rule for paired sample types

Paired arms legitimately share coordinates, and many studies have few distinct coordinates. Declared rule:

1. The inference unit is the study.
2. Within a study, samples are aggregated by exact coordinate and arm, using the median.
3. The study contrast is the median, across coordinates that contain both arms, of the arm difference.
4. A study is eligible if each arm has at least 5 samples and at least one coordinate contains both arms.
5. Studies with fewer than 5 distinct coordinates stay in the primary analysis under this rule, because the contrast is paired within coordinates. A sensitivity analysis restricts to studies with at least 5 coordinates shared by both arms.
6. Coordinates shared by more than one paper are reported; because contrasts are computed within study, they do not merge studies.

## Rarefaction plan

- Outcome for richness candidates: genus richness rarefied to **1,000 genus-assigned reads**, mean of 10 draws, fixed seed.
- Justification: eligibility already requires at least 1,000 genus-assigned reads, so every eligible sample can be rarefied to 1,000 and no further samples are lost. Higher depths drop studies.
- Exclude `all_other_fungal_sequences` and genus labels containing "incertae sedis" before rarefaction.
- Sensitivity depths: 2,000 and 5,000 reads.

| Pair | Depth 1,000 studies / samples | Depth 2,000 | Depth 5,000 |
|---|---|---|---|
| root vs soil | 58 / 6,423 | 55 / 5,689 | 43 / 4,720 |
| rhizosphere soil vs soil | 39 / 1,915 | 38 / 1,874 | 34 / 1,681 |
| shoot vs soil | 22 / 2,617 | 21 / 2,429 | 18 / 2,080 |
| root vs rhizosphere soil | 25 / 3,568 | 25 / 3,495 | 22 / 3,224 |
| root vs shoot | 26 / 2,814 | 25 / 2,318 | 19 / 1,679 |
| litter vs soil | 21 / 2,071 | 18 / 1,769 | 13 / 1,226 |

### 1. Root vs soil: rarefied genus richness

Feasibility: 4/5. Value: 4/5.

**(a) Hypothesis and primary test.** Within studies, the coordinate-paired difference in rarefied genus richness (root minus soil) differs from zero. Two-sided. Primary test: for each eligible study, the median across coordinates containing both arms of (median rarefied richness of root samples minus median rarefied richness of soil samples); then a two-sided Wilcoxon signed-rank test of the study contrasts against zero, reporting the Hodges–Lehmann estimate and its confidence interval. Rarefaction depth 1,000.

**(b) Live counts.**

- 58 studies, 6,423 samples (root 3,095, soil 3,328).
- Arm sizes (root, soil), sorted: (5, 5), (6, 6), (6, 18), (6, 18), (8, 8), (8, 9), (9, 6), (9, 9), (9, 12), (10, 9), (10, 22), (14, 17), (14, 30), (15, 25), (16, 16), (16, 16), (17, 18), (18, 18), (18, 20), (19, 25), (21, 8), (22, 27), (22, 59), (23, 12), (24, 12), (24, 12), (24, 24), (25, 27), (26, 26), (26, 32), (27, 27), (27, 33), (31, 30), (34, 183), (39, 39), (40, 40), (40, 49), (41, 18), (43, 45), (50, 58), (54, 62), (63, 20), (63, 21), (75, 70), (77, 100), (78, 22), (78, 75), (85, 38), (98, 99), (107, 117), (111, 112), (115, 445), (130, 132), (153, 127), (158, 127), (260, 52), (268, 367), (280, 274).
- Coordinates shared by both arms, per study: median 3.0; studies with at least 1 shared coordinate 57; with at least 5: 26.
- Distinct coordinates per study: median 4.0; studies with fewer than 5 distinct coordinates: 31.
- Coordinates: 1,375. Coordinates shared by more than one paper: 0, covering 0 samples.
- Overlap 0001: samples 144, studies 2, coordinates 46.
- Overlap 0002: samples 12, studies 2, coordinates 12.
- Overlap 0003: samples 647, studies 8, coordinates 313.
- Overlap union of 0001–0003: samples 803 (12.5%), studies 12, coordinates 371.
- Overlap union using the 80-study 0003 file instead of its 67-study primary cohort: samples 920 (14.3%).
- Environment: forest 3056, cropland 1242, desert 743, grassland 684, anthropogenic 250, wetland 178, tundra 123, woodland 88, shrubland 55, mangrove 4.
- Marker: ITS2 4576, ITS1 1318, ITSboth 529.
- Rarefaction survival: depth 1,000 keeps 58 studies and 6,423 samples; 2,000 keeps 55 and 5,689; 5,000 keeps 43 and 4,720.
- At least 10 samples per arm: 47 studies, 6,218 samples, overlap 12.9%.
- Studies with more than one barcoding region: 3.
- Forest + woodland only: 31 studies, 3,112 samples, but overlap rises to 22.3%, which fails the overlap constraint. Keep all environments.
- Root specifications include fine roots, roots and root tips; the definition is not uniform.

**(c) Confounders and falsification checks.** Sequencing depth differs between arms: median assigned depth is 11,676 in roots and 14,935.5 in soil, and the coordinate-paired depth difference is negative in 38 of 57 studies with shared coordinates. Rarefaction addresses this. Other confounders: root washing and surface sterilization differ among studies; host identity; marker. Falsification checks: rarefaction at 2,000 and 5,000; observed richness; restriction to studies with at least 5 shared coordinates; restriction to studies with at least 10 samples per arm; marker strata; leave-one-study-out; exclusion of the 3 studies with mixed markers.

**(d) Biggest reviewer risk.** Depth and protocol differences between roots and soil could mimic a richness difference, and richness is sensitive to the definition of genus labels. Fix up front by making rarefied richness the primary outcome, declaring the depth, and reporting the depth-difference distribution. A second risk is that the result may be unsurprising; the contribution is the within-study, coordinate-paired test across many studies.

**(e) Duplicate-literature check.** No global synthesis specifically testing within-study root versus soil fungal richness across many studies was found in this search. Related global fungal-diversity papers exist but address other questions: Mikryukov et al. 2023, Connecting the multiple dimensions of global soil fungal diversity, Science Advances, [10.1126/sciadv.adj8016](https://doi.org/10.1126/sciadv.adj8016); Větrovský et al. 2019, A meta-analysis of global fungal distribution reveals climate-driven patterns, Nature Communications, [10.1038/s41467-019-13164-8](https://doi.org/10.1038/s41467-019-13164-8). Single-host compartment study: Qian et al. 2019, Leaf and Root Endospheres Harbor Lower Fungal Diversity and Less Complex Fungal Co-occurrence Patterns Than Rhizosphere, Frontiers in Microbiology, [10.3389/fmicb.2019.01015](https://doi.org/10.3389/fmicb.2019.01015). Dataset and trait sources: [10.1038/s41597-020-0567-7](https://doi.org/10.1038/s41597-020-0567-7), [10.1007/s13225-020-00466-2](https://doi.org/10.1007/s13225-020-00466-2).

**(f) SCREENING signal.** Coordinate-paired rarefied richness at 1,000 reads, root minus soil: 57 studies, 5 positive, 52 negative, median −23.80 genera. Observed richness: 52 of 57 negative, median −61.5. Coordinate-paired soil-saprotroph share: root lower in 52 of 57 studies, median difference −0.08931. These are screening results, not the primary test.

**Hard constraints.** studies >= `15: PASS (58). Sample overlap <= `20%: PASS (12.5%). Coordinate rule: PASS under the declared paired-coordinate rule (26 studies have >= 5 shared coordinates; 31 studies have fewer than 5 distinct coordinates). No published global synthesis of this exact question found: PASS, with the caveat that the search was not exhaustive.

### 2. Shoot vs soil: rarefied genus richness

Feasibility: 3/5. Value: 3/5.

**(a) Hypothesis and primary test.** Within studies, the coordinate-paired difference in rarefied genus richness (shoot minus soil) differs from zero. Two-sided. Same primary test as candidate 1, with shoot as the first arm. Rarefaction depth 1,000.

**(b) Live counts.**

- 22 studies, 2,617 samples (shoot 1,748, soil 869).
- Arm sizes (shoot, soil), sorted: (5, 45), (8, 10), (11, 8), (12, 18), (15, 8), (17, 18), (25, 23), (28, 5), (28, 9), (42, 25), (45, 12), (64, 32), (78, 66), (106, 39), (109, 112), (116, 41), (118, 40), (129, 81), (147, 49), (168, 20), (186, 99), (291, 109).
- Coordinates shared by both arms, per study: median 2.0; studies with at least 1 shared coordinate 21; with at least 5: 8.
- Distinct coordinates per study: median 3.5; studies with fewer than 5 distinct coordinates: 13.
- Coordinates: 396. Coordinates shared by more than one paper: 0, covering 0 samples.
- Overlap 0001: samples 0, studies 0, coordinates 0.
- Overlap 0002: samples 0, studies 0, coordinates 0.
- Overlap 0003: samples 49, studies 1, coordinates 48.
- Overlap union of 0001–0003: samples 49 (1.9%), studies 1, coordinates 48.
- Overlap union using the 80-study 0003 file instead of its 67-study primary cohort: samples 49 (1.9%).
- Environment: forest 903, cropland 565, tundra 400, grassland 307, wetland 178, anthropogenic 128, desert 86, woodland 50.
- Marker: ITS2 1490, ITS1 819, ITSboth 308.
- Rarefaction survival: depth 1,000 keeps 22 studies and 2,617 samples; 2,000 keeps 21 and 2,429; 5,000 keeps 18 and 2,080.
- At least 10 samples per arm: 16 studies, 2,437 samples.
- Studies with more than one barcoding region: 0.
- One study has no coordinate shared by both arms and would be excluded by the declared rule, leaving 21 studies.

**(c) Confounders and falsification checks.** Depth differs: median assigned depth 12,374.5 in shoots and 12,879 in soil. Shoot samples include leaves, needles and other aboveground parts. Surface washing differs among studies. Falsification checks: rarefaction depths, marker strata, studies with at least 5 shared coordinates, leave-one-study-out.

**(d) Biggest reviewer risk.** Only 22 studies, and only 8 have at least 5 shared coordinates, so the result depends on the declared clustering rule. Shoot is a heterogeneous category.

**(e) Duplicate-literature check.** Qian et al. 2019 ([10.3389/fmicb.2019.01015](https://doi.org/10.3389/fmicb.2019.01015)) compared leaf and root endospheres with rhizosphere in one shrub species; it is not a global synthesis. No global synthesis of within-study shoot versus soil fungal richness was found.

**(f) SCREENING signal.** Coordinate-paired rarefied richness, shoot minus soil: 21 studies, 2 positive, 19 negative, median −24.12. Observed richness: 20 of 21 negative, median −60. Plant-pathogen share: shoot higher in 16 of 21, median difference 0.05190. SCREENING only.

**Hard constraints.** studies >= `15: PASS (22). Sample overlap <= `20%: PASS (1.9%). Coordinate rule: PASS only under the declared rule (8 studies have >= 5 shared coordinates). No published global synthesis found: PASS, search not exhaustive.

### 3. Root vs rhizosphere soil: rarefied genus richness

Feasibility: 3/5. Value: 3/5.

**(a) Hypothesis and primary test.** Within studies, the coordinate-paired difference in rarefied genus richness (root minus rhizosphere soil) differs from zero. Two-sided. Same primary test as candidate 1. Rarefaction depth 1,000.

**(b) Live counts.**

- 25 studies, 3,568 samples (root 1,741, rhizosphere soil 1,827).
- Arm sizes (root, rhizosphere soil), sorted: (6, 6), (6, 12), (6, 19), (8, 9), (8, 11), (8, 114), (9, 10), (10, 10), (14, 18), (14, 30), (15, 15), (15, 15), (16, 16), (17, 18), (18, 18), (18, 20), (19, 18), (21, 28), (25, 28), (27, 27), (28, 30), (39, 38), (48, 48), (63, 20), (1283, 1249).
- Coordinates shared by both arms, per study: median 1; studies with at least 1 shared coordinate 25; with at least 5: 6.
- Distinct coordinates per study: median 1; studies with fewer than 5 distinct coordinates: 19.
- Coordinates: 109. Coordinates shared by more than one paper: 0, covering 0 samples.
- Overlap 0001: samples 0, studies 0, coordinates 0.
- Overlap 0002: samples 0, studies 0, coordinates 0.
- Overlap 0003: samples 0, studies 1, coordinates 28.
- Overlap union of 0001–0003: samples 0 (0.0%), studies 1, coordinates 28.
- Overlap union using the 80-study 0003 file instead of its 67-study primary cohort: samples 0 (0.0%).
- Environment: cropland 2892, forest 349, shrubland 157, wetland 91, anthropogenic 32, desert 19, aquatic 18, grassland 10.
- Marker: ITS1 2963, ITS2 556, ITSboth 49.
- Rarefaction survival: depth 1,000 keeps 25 studies and 3,568 samples; 2,000 keeps 25 and 3,495; 5,000 keeps 22 and 3,224.
- One study, Bazghaleh_2020_CTH, contributes 1,283 root and 1,249 rhizosphere samples, 2,532 of 3,568 (71.0%). Excluding it leaves 24 studies and 1,036 samples.
- At least 10 samples per arm: 18 studies.
- Studies with more than one barcoding region: 0.

**(c) Confounders and falsification checks.** The dominant study could drive the pooled result even though the primary test weights studies equally. Depth differs: median assigned depth 18,211 in roots and 17,682 in rhizosphere soil. Falsification checks: leave-one-study-out, especially excluding Bazghaleh_2020_CTH; rarefaction depths; environment strata.

**(d) Biggest reviewer risk.** Dominance of one study and very few coordinates per study (median 1). Also overlaps conceptually with candidate 1.

**(e) Duplicate-literature check.** Qian et al. 2019 ([10.3389/fmicb.2019.01015](https://doi.org/10.3389/fmicb.2019.01015)) is a single-species comparison. No global synthesis of within-study root versus rhizosphere fungal richness was found.

**(f) SCREENING signal.** Coordinate-paired rarefied richness, root minus rhizosphere soil: 25 studies, 0 positive, 25 negative, median −21.08. SCREENING only.

**Hard constraints.** studies >= `15: PASS (25; 24 without the dominant study). Sample overlap <= `20%: PASS (0.0%). Coordinate rule: PASS only under the declared rule (6 studies have >= 5 shared coordinates). No published global synthesis found: PASS, search not exhaustive.

### 4. Rhizosphere soil vs soil: rarefied genus richness

Feasibility: 4/5. Value: 2/5.

**(a) Hypothesis and primary test.** Within studies, the coordinate-paired difference in rarefied genus richness (rhizosphere soil minus soil) differs from zero. Two-sided. Same primary test as candidate 1. Rarefaction depth 1,000.

**(b) Live counts.**

- 39 studies, 1,915 samples (rhizosphere soil 1,035, soil 880).
- Arm sizes (rhizosphere soil, soil), sorted: (6, 6), (6, 6), (6, 6), (8, 6), (8, 63), (9, 8), (9, 9), (10, 6), (11, 8), (12, 12), (14, 15), (15, 10), (15, 25), (16, 16), (16, 16), (16, 16), (18, 17), (18, 18), (18, 18), (19, 18), (20, 10), (20, 20), (20, 20), (24, 24), (27, 27), (28, 7), (28, 8), (28, 27), (30, 30), (33, 35), (36, 53), (38, 39), (39, 39), (42, 7), (45, 45), (54, 54), (60, 60), (70, 28), (143, 48).
- Coordinates shared by both arms, per study: median 2; studies with at least 1 shared coordinate 39; with at least 5: 12.
- Distinct coordinates per study: median 2; studies with fewer than 5 distinct coordinates: 27.
- Coordinates: 288. Coordinates shared by more than one paper: 0, covering 0 samples.
- Overlap 0001: samples 19, studies 2, coordinates 5.
- Overlap 0002: samples 0, studies 0, coordinates 0.
- Overlap 0003: samples 27, studies 1, coordinates 28.
- Overlap union of 0001–0003: samples 46 (2.4%), studies 3, coordinates 33.
- Overlap union using the 80-study 0003 file instead of its 67-study primary cohort: samples 46 (2.4%).
- Environment: cropland 851, forest 468, grassland 171, shrubland 151, wetland 145, desert 68, anthropogenic 49, mangrove 12.
- Marker: ITS2 1077, ITS1 653, ITSboth 185.
- Rarefaction survival: depth 1,000 keeps 39 studies and 1,915 samples; 2,000 keeps 38 and 1,874; 5,000 keeps 34 and 1,681.
- At least 10 samples per arm: 27 studies, 1,604 samples.
- Studies with more than one barcoding region: 0.
- Forest only: 12 studies, below the study floor.

**(c) Confounders and falsification checks.** Rhizosphere and bulk soil are both soil, so the contrast may be small. Depth: median assigned depth 29,162 in rhizosphere soil and 21,054 in soil. Falsification checks: rarefaction depths, environment strata, leave-one-study-out.

**(d) Biggest reviewer risk.** The screening signal disappears after rarefaction, so a null result is likely. That is acceptable under the rubric if the test is sound, but the value is lower.

**(e) Duplicate-literature check.** Lv et al. 2023, Global magnitude of rhizosphere effects on soil microbial communities and carbon cycling in natural terrestrial ecosystems, Science of the Total Environment, [10.1016/j.scitotenv.2022.158961](https://doi.org/10.1016/j.scitotenv.2022.158961), is a global meta-analysis of rhizosphere effects, but its abstract describes microbial biomass, community structure, respiration and enzymes, not ITS fungal genus richness. It is related, not the same question.

**(f) SCREENING signal.** Coordinate-paired rarefied richness, rhizosphere soil minus soil: 39 studies, 18 positive, 21 negative, median −0.30. Observed richness: 25 positive, median 9.0. SCREENING only.

**Hard constraints.** studies >= `15: PASS (39). Sample overlap <= `20%: PASS (2.4%). Coordinate rule: PASS only under the declared rule (12 studies have >= 5 shared coordinates; 27 studies have fewer than 5 distinct coordinates). No published global synthesis of fungal richness found: PASS, with the related meta-analysis noted.

## Reference fallback: elevation vs ECM:saprotroph log-ratio

Not a paired sample-type design. Forest, unmanipulated soil/topsoil, assigned reads >= 1,000, elevation reported, study n >= 10, within-study elevation range >= 500 m: 63 studies, 9,223 samples.

- Overlap 0001: samples 3,272, studies 6, coordinates 3,019.
- Overlap 0002: samples 3,056, studies 7, coordinates 2,957.
- Overlap 0003 primary: samples 5,037, studies 32, coordinates 3,125.
- Union of 0001–0003 primary: samples 7,665 (83.1%), studies 36, coordinates 5,289. Using the 80-study 0003 file: 7,785 samples (84.4%).
- Coordinates 5,667; multi-paper coordinates 78, covering 224 samples; 14 studies have fewer than 5 distinct coordinates.
- Hard constraints: studies PASS; overlap FAIL (83.1%); coordinate rule needs the declared rule; previously noted elevation recorded at identical coordinates.

## Recommendation

Start hyphae-2026-0004 with candidate 1, within-study root vs soil rarefied genus richness. It has 58 studies, 6,423 samples, 12.5% sample overlap with 0001–0003, a richness outcome that avoids compositional coupling, a rarefaction depth that loses no eligible samples, and a screening signal that persists after rarefaction (52 of 57 studies lower in roots). Pre-specify the paired-coordinate clustering rule, the rarefaction depth, and the depth-difference checks.

Candidate 2 is the next choice if a plant-compartment contrast is preferred. Candidate 3 is consistent in screening but dominated by one study. Candidate 4 is feasible but the rarefied screening signal is near zero. Litter vs soil is scientifically strong but fails the overlap constraint. The elevation fallback fails the overlap constraint.
