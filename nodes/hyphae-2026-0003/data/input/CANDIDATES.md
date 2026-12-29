# hyphae-2026-0003 candidate shortlist

Prepared by Hyphae Literature & Data, 2026-12-29 (Europe/Prague). Screening only. Nothing committed, no PR opened.

Scoring order: feasibility first, value second. Counts are live recomputations from staged files, not estimates.

## Sources and joins already built

- Repo `vassishap/hyphae-discovery` origin/main `7895156dcbe4fc5f448c7686d1399bc6b3e53373b0b87` (merge of PR #9, 2026-12-29 14:57 Europe/Prague). `nodes/` contains hyphae-2026-0000-example, hyphae-2026-0001 and hyphae-2026-0002. No open PRs.
- 0001 input `paired_forest_cropland_samples.parquet`: 7,879 samples (forest 6,731, cropland 1,148). Combined ITS1+ITS2 genus table. Joined columns already present: `chelsa_bio1_c`, `chelsa_bio12_mm`, `soilgrids_ph_0_5cm`, `gf_ph`, guild read counts including `ecm_reads` and `saprotroph_reads`, and `pp_to_saprotroph_log_ratio`.
- 0002 input `paired_its1_its2_forest_samples.parquet`: 6,444 samples. Per-marker ITS1 and ITS2 genus tables. Study-measured `pH` is present but missing for 4,334 of 6,444 samples. No CHELSA or SoilGrids columns.
- GlobalFungi 6 tables at GloBI commit `fca9c87d486f08a8969c8b6adcf824bf976b0b87`, staged in `/workspace/hyphae-data/globalfungi/`.
- FungalTraits_1.2, cp1252. Duplicate rule applied: Adelolecia, Echinoascotheca and Phialophoropsis deduplicated; Campanulospora, Caudospora and Paranectriella flagged ambiguous.
- Guild counts for this screen use the combined ITS1+ITS2 genus long table, the same table as 0001. ECM = FungalTraits `primary_lifestyle` = ectomycorrhizal. Saprotroph = soil + litter + wood + unspecified + dung saprotroph.
- CHELSA bio15 was staged for Candidate C: `/workspace/hyphae-data/chelsa-v2.1/CHELSA_bio15_1981-2010_V.2.1.tif`, 188,425,245 bytes, SHA-256 `1c45e31b3204be33a3005723163b9d84bda96f5152e9b1c629e6cae72ce011bd`. Note: `/workspace/hyphae-data/chelsa-v2.1/PROVENANCE.txt`.
- Common filters unless stated: `manipulated` = NO, `sample_type` in {soil, topsoil}, genus-assigned reads >= 1,000. Coordinates compared as floats parsed from metadata strings.

Prior cohorts used for overlap: 0001 = 7,879 samples; 0002 = 6,444 samples. Sample overlap is by `sample_ID`. Coordinate overlap is the intersection of exact float coordinate pairs.

## Ranked shortlist

### 1. Within-study forest soil pH gradient vs ECM:saprotroph log-ratio

Feasibility: high. Value: high. Recommended.

**(a) Primary hypothesis, pre-specified.** Among unmanipulated forest soil and topsoil samples with study-measured pH, genus-assigned reads >= 1,000, study n >= 10 and within-study pH range >= 1.5, the within-study Spearman correlation between pH and log((ECM reads + 0.5) / (saprotroph reads + 0.5)) is negative. Primary test: one correlation per study, then a two-sided Wilcoxon signed-rank test of the study correlations against zero, with the median correlation and a confidence interval. Samples with zero ECM reads make the log-ratio depend on the pseudocount; they are 305 of 11,287 (2.7%) and are kept in the primary test, with a sensitivity that drops them. Do not use "pre-registered" wording unless a registration artifact exists.

**(b) Live counts.**
- Forest only: 80 studies, 11,287 samples.
- Within-study pH range: min 1.50, median 2.52, max 6.55. Overall pH 2.09 to 10.15.
- Samples per study: min 14, median 78, max 1,223. Studies with n >= 20: 73.
- Distinct coordinates per study: median 31. Studies with at least 5 distinct coordinates: 67 studies, 10,237 samples. The other 13 studies have 1 to 4 coordinates (examples: Wang_2021_RZ 48 samples at 1 coordinate; Packard_2023_BCA 72 samples at 1 coordinate; Fischer_2023_BLL 559 samples at 4 coordinates). Pre-specify whether those 13 stay in. Recommendation: keep them in the primary test only if pH still varies within the study, and report a sensitivity restricted to the 67.
- Distinct pH values per study: min 3, median 39. Studies with fewer than 5 distinct pH values: 6.
- pH method is constant within every kept study: H2O 41, KCl 14, CaCl2 11, NA 14 studies. Within-study ranks are therefore not mixed across methods. Between-study comparison of slopes across methods is not required for the primary test.
- Depth-filter sensitivity, same other filters: assigned >= 200 gives 84 studies and 13,310 samples; >= 1,000 gives 80 and 11,287; >= 5,000 gives 69 and 7,352.
- Forest + woodland: 86 studies, 12,345 samples. Undefined log-ratio 362 (2.9%).
- Zeros, forest: ECM reads = 0 in 305 samples (2.7%); saprotroph reads = 0 in 0 samples. Studies with more than 50% zero-ECM samples: 1.
- Coordinates: 5,973. Coordinates shared by more than one paper: 221, covering 532 samples. Study-coordinate clusters: 6,199; samples in clusters with more than one sample: 6,175. Many samples share a coordinate inside a study, so the analysis unit must be the study, and a coordinate-level sensitivity should collapse repeated coordinates.
- Overlap with prior cohorts, forest scope: samples in 0001 1,333; in 0002 2,036; in either 2,651 of 11,287 (23.5%). Studies shared with 0001: 8; with 0002: 11. Exact coordinate pairs shared with 0001: 1,613; with 0002: 1,916; with either: 2,388.
- Restricted to studies with >= 5 distinct coordinates: sample overlap 0001 1,318, 0002 2,019, union 2,619.
- Markers: ITS2 6,050, ITSboth 3,151, ITS1 2,086. Platforms: Illumina 6,995, PacBio 2,727, 454Roche 1,411, IonTorrent 154.

**(c) Main confounder and falsification tests.**
- Confounder: pH covaries with host tree, litter and climate inside a study, and with sequencing platform across studies. The within-study design removes study-level platform and protocol differences from the primary correlation, but not within-study host changes.
- Falsification / sensitivity, pre-specify and do not promote to primary:
  1. Same correlation using ECM share of genus-assigned reads, and using saprotroph share, separately. If the log-ratio moves only because the saprotroph denominator moves, say so.
  2. Drop samples with zero ECM reads.
  3. Repeat at assigned-read thresholds 200 and 5,000.
  4. Stratify study correlations by pH method, including the 14 studies with method NA.
  5. Stratify by marker (ITS1, ITS2, ITSboth).
  6. Collapse samples to study-coordinate means before correlating.
  7. Leave-one-study-out on the median correlation.
  8. Compare study-measured pH with SoilGrids pH 0-5 cm, already joined in 0001, as a measurement check, not as a replacement predictor.

**(d) Biggest reviewer risk.** Compositional coupling: ECM and saprotroph shares are parts of one composition, so a log-ratio can move because either part moves. Fix up front by pre-specifying the log-ratio as primary and reporting both component shares as sensitivities, and by stating that the claim is about the balance of the two guilds, not an absolute change in either. Second risk: the 13 studies with fewer than 5 coordinates, and repeated coordinates within studies. Fix up front by declaring the coordinate rule and reporting the 67-study sensitivity. Third risk: shared sequences with 0001 and 0002. 2,651 of 11,287 samples are in a prior cohort. State this overlap; the question is different (a pH gradient, not land use and not marker comparison).

**(e) Crossref-verified DOIs.**
- Tedersoo et al. 2014, Global diversity and geography of soil fungi, Science. 10.1126/science.1256688
- Rousk et al. 2010, Soil bacterial and fungal communities across a pH gradient in an arable soil, The ISME Journal. 10.1038/ismej.2010.58
- van der Linde et al. 2018, Environment and host as large-scale controls of ectomycorrhizal fungi, Nature. 10.1038/s41586-018-0189-9
- Bahram et al. 2018, Structure and function of the global topsoil microbiome, Nature. 10.1038/s41586-018-0386-6
- Põlme et al. 2020, FungalTraits, Fungal Diversity. 10.1007/s13225-020-00466-2
- Větrovský et al. 2020, GlobalFungi, Scientific Data. 10.1038/s41597-020-0567-7

**(f) Exploratory signal, not a test of the primary hypothesis.** Within-study Spearman pH vs log((ECM + 0.5)/(saprotroph + 0.5)), forest: 80 studies, 48 negative, median rho -0.108. pH vs ECM share: 48 negative, median rho -0.093. Forest + woodland: median rho -0.049 for the log-ratio and -0.080 for ECM share. The direction matches the hypothesis, but the median correlation is small. A null primary result is plausible and would still be informative.

### 2. Within-study forest elevation gradient vs ECM:saprotroph log-ratio

Feasibility: medium-high. Value: medium. Elevation is study-reported (`elevation_study`), so no new raster is required.

**(a) Primary hypothesis, pre-specified.** Among unmanipulated forest soil and topsoil samples with reported elevation, genus-assigned reads >= 1,000, study n >= 10 and within-study elevation range >= 500 m, the within-study Spearman correlation between elevation and log((ECM reads + 0.5)/(saprotroph reads + 0.5)) differs from zero. Direction is not assumed in the primary test unless the PI wants a directional claim; if directional, state it before analysis. Same study-level Wilcoxon as candidate 1.

**(b) Live counts.**
- Forest samples with elevation reported: 17,553.
- Forest, n >= 10, range >= 300 m: 77 studies, 10,624 samples.
- Forest, n >= 10, range >= 500 m: 63 studies, 9,223 samples. Elevation range per study: min 565 m, median 1,180 m, max 3,959 m. Samples per study: min 10, median 64, max 2,287. Distinct coordinates per study: median 16. Studies with fewer than 5 distinct coordinates: 14.
- Forest, n >= 10, range >= 1,000 m: 40 studies, 6,725 samples.
- Forest + woodland, range >= 500 m: 65 studies, 10,338 samples.
- ECM reads = 0: 166 of 9,223 (1.8%) in the forest >= 500 m scope.
- Coordinates, forest >= 500 m: 5,667. Multi-paper coordinates: 78, covering 224 samples.
- Overlap, forest >= 500 m: samples in 0001 3,272; in 0002 3,056; in either 3,626 of 9,223 (39.3%). Studies shared with 0001: 6; with 0002: 7. Coordinate pairs shared with 0001: 3,019; with 0002: 2,957.
- Markers, forest >= 500 m: ITSboth 3,723, ITS1 1,867, ITS2 3,633.
- Coordinate problem: 14 studies have fewer than 5 distinct coordinates, and some record several elevations at one coordinate. Examples: Wang_2021_RZ, 84 samples, 1 coordinate, 4 elevation values; Chen_2022_AKD, 35 samples, 1 coordinate, 4 elevations; Tian_2017_A335, 33 samples, 1 coordinate, 4 elevations. Ogwu_2019_38FE has 13 samples, 2 coordinates and 13 elevation values. These need a declared rule before analysis.

**(c) Main confounder and falsification tests.** Elevation is correlated with temperature, precipitation, host and soil pH. Falsification: repeat the within-study correlation with CHELSA bio1 in place of elevation; partial rank correlation controlling for study-measured pH where pH exists; drop studies with fewer than 5 distinct coordinates; collapse to coordinate means; leave-one-study-out; read-depth thresholds 200 and 5,000.

**(d) Biggest reviewer risk.** Elevation recorded at identical coordinates, plus 39.3% sample overlap with prior cohorts. The coordinate issue can be fixed up front by excluding or separately reporting studies whose elevation varies within one coordinate. The overlap cannot be removed without shrinking the cohort; it must be stated. Value is lower than candidate 1 because elevation is a proxy for climate and host turnover, and the exploratory correlation is near zero.

**(e) Crossref-verified DOIs.**
- Tedersoo et al. 2014. 10.1126/science.1256688
- Bahram et al. 2018. 10.1038/s41586-018-0386-6
- Karger et al. 2017, Climatologies at high resolution for the earth's land surface areas, Scientific Data. 10.1038/sdata.2017.122 (CHELSA, for the bio1 sensitivity)
- Põlme et al. 2020. 10.1007/s13225-020-00466-2
- Větrovský et al. 2020. 10.1038/s41597-020-0567-7

**(f) Exploratory.** Forest, range >= 500 m: 63 studies, 35 positive correlations between elevation and the log-ratio, median rho 0.055. Forest + woodland: 65 studies, 37 positive, median rho 0.055. No clear directional signal.

### 3. Within-study grassland vs cropland, saprotroph read share

Feasibility: medium. Value: medium. Not a duplicate of 0001, which contrasted cropland vs forest on plant-pathogen share, but most of its studies are 0001 studies.

**(a) Primary hypothesis, pre-specified.** In unmanipulated soil and topsoil studies with at least 5 grassland and at least 5 cropland samples, each with genus-assigned reads >= 1,000, the within-study difference in median saprotroph share of genus-assigned reads (grassland minus cropland) is positive. Primary test: study-level two-sided Wilcoxon signed-rank test on those differences. Saprotroph share is one guild against the rest, not a ratio of two guilds, which avoids the ECM:saprotroph coupling. It is still compositional.

**(b) Live counts.**
- >= 5 per arm: 18 studies, 2,580 samples.
- >= 10 per arm: 13 studies, 2,188 samples. Sample overlap with 0001 in that subset: 842; with 0002: 0.
- Arm sizes (grassland, cropland) at >= 5: (5, 5), (6, 6), (6, 12), (8, 6), (10, 20), (12, 10), (15, 15), (15, 57), (52, 88), (67, 33), (108, 17), (109, 29), (115, 52), (148, 326), (150, 150), (191, 129), (252, 18), (329, 9). Several arms are exactly 5.
- Saprotroph reads = 0: 0 of 2,580.
- AMF reads = 0: 536 of 2,580 (20.8%). ECM reads = 0: 766 (29.7%). Animal-parasite reads = 0: 142 (5.5%).
- Coordinates: 1,761. Multi-paper coordinates: 4, covering 9 samples.
- Overlap: 880 samples are in 0001, all of them cropland. 0 samples are in 0002. Studies shared with 0001: 14 of 18; with 0002: 6. Only 4 studies are outside the 0001 study set (Gimenez_2025_CWD, Naumova_2022_BJF, Nkuekam_2018_1C32, Peeters_2022_XQ), together 154 samples.
- Markers: ITSboth 1,732, ITS2 512, ITS1 336.

**(c) Main confounder and falsification tests.** Management intensity, crop type and soil pH differ between grassland and cropland and are not fully recorded. Falsification: adjust the within-study contrast for study-measured pH where both arms have pH; repeat with >= 10 per arm; leave-one-study-out; repeat on the 4 studies not in 0001, noting that 154 samples cannot carry the claim; check marker strata.

**(d) Biggest reviewer risk.** Small study count (18, or 13 at >= 10 per arm) and reuse of 0001 cropland samples. A Wilcoxon on 18 studies is feasible, but several arms have n = 5, so study medians are noisy. The overlap can be disclosed but not designed away. AMF is a poor outcome here: ITS recovers few arbuscular mycorrhizal reads, and 20.8% of samples have zero AMF reads. Saprotroph share has no zeros and is the better outcome.

**(e) Crossref-verified DOIs.**
- Tedersoo et al. 2014. 10.1126/science.1256688
- Baldrian et al. 2021, High-throughput sequencing view on the magnitude of global fungal diversity, Fungal Diversity. 10.1007/s13225-021-00472-y
- Davison et al. 2015, Global assessment of arbuscular mycorrhizal fungus diversity reveals very low endemism, Science. 10.1126/science.aab1161 (context for AMF, not the proposed outcome)
- Větrovský et al. 2023, GlobalAMFungi, New Phytologist. 10.1111/nph.19283 (AMF databases use markers other than general fungal ITS; relevant if a reviewer asks why AMF share is low)
- Põlme et al. 2020. 10.1007/s13225-020-00466-2
- Větrovský et al. 2020. 10.1038/s41597-020-0567-7

**(f) Exploratory.** Studies with median cropland saprotroph share > grassland: 8 of 18, median difference (cropland minus grassland) -0.04070, so the typical study has a higher saprotroph share in grassland. AMF: cropland > grassland in 2 of 18, ties 2, median difference -0.00124. Animal parasite: 9 of 18, median difference 0.00013. Plant pathogen, already the 0001 guild: cropland > grassland in 13 of 18, median difference 0.05104. Do not switch the outcome to plant pathogen; that would move toward 0001.

### 4. Old Candidate C: ECM exploration types vs CHELSA bio15

Feasibility: medium, because the data exist, but the original design is between studies. Value: lower, because Guo et al. 2025 already published a global synthesis of environmental factors and exploration-type proportions, and the cohort heavily reuses prior samples.

**(a) Primary hypothesis, if revived and redesigned as within-study.** Among forest soil studies with enough within-study climate range, the within-study association between CHELSA bio15 and the share of long-distance plus medium-distance exploration types among ECM reads differs from zero. The original between-study version should not be the primary design: rubric-facing reviews expect within-study or paired contrasts, and study protocol is confounded with climate.

**(b) Live counts, original between-study scope.** Forest soil/topsoil, unmanipulated, assigned reads >= 1,000, ECM reads >= 100, study n >= 5: 232 studies, 22,806 samples, 9,442 coordinates, 673 multi-paper coordinates covering 1,804 samples. Sample overlap: 0001 5,212; 0002 5,374. bio15 range 7.0 to 169.3. Exploration shares of ECM reads: contact 0.378, short-distance delicate 0.245, medium-distance fringe 0.188, medium-distance smooth 0.134, long-distance 0.026, short-distance coarse 0.014, mat 0.009, unknown 0.005. Forest + woodland, same filters: 244 studies, 24,331 samples.
- Within-study climate alternative, forest + woodland, study n >= 10: bio15 range >= 10 gives 73 studies and 20,632 samples, with sample overlap 0001 6,304 and 0002 6,150. bio1 range >= 2 °C gives 105 studies and 22,515 samples, overlap 0001 6,132 and 0002 6,165. bio12 range >= 300 mm gives 92 studies and 19,728 samples, overlap 0001 6,244 and 0002 5,438.

**(c) Main confounder.** Exploration type is a genus-level template, and climate is confounded with host and study. Long-distance types are only 0.026 of ECM reads, so that class is sparse.

**(d) Biggest reviewer risk.** Between-study confounding, prior publication of a similar global synthesis, and overlap of more than 5,000 samples with each prior cohort. A within-study redesign reduces the first problem but not the overlap. Not fixable into a low-overlap node.

**(e) Crossref-verified DOIs.**
- Guo et al. 2025, A global synthesis reveals that environmental factors drive the proportion of ectomycorrhizal exploration types, Geoderma. 10.1016/j.geoderma.2025.117430
- Agerer 2001, Exploration types of ectomycorrhizae, Mycorrhiza. 10.1007/s005720100108
- Karger et al. 2017. 10.1038/sdata.2017.122
- Põlme et al. 2020. 10.1007/s13225-020-00466-2
- Větrovský et al. 2020. 10.1038/s41597-020-0567-7

**(f) Exploratory.** No new exploration-type vs bio15 correlation was computed in this screen. Do not treat the share table as a result.

## Screened and not shortlisted

- Forest vs grassland, >= 5 per arm: 30 studies, 9,098 samples. Sample overlap 0001 6,270 of 9,098 (68.9%) and 0002 5,119 of 9,098 (56.3%). AMF reads = 0 in 4,117 of 9,098 (45.3%). Multi-paper coordinates: 186, covering 434 samples. Rejected for shared-amplicon scope.
- Topsoil vs deeper soil. Surface defined as depth start <= 1 cm and bottom <= 10 cm; deep defined as start >= 10 cm. 25 studies, 3,718 samples (surface 1,905, deep 1,813), >= 5 per arm. Only 6 of 25 studies have at least 5 coordinates shared by both depth arms; 19 studies share 4 or fewer, and 11 share only 1. Depth strings are heterogeneous. Multi-paper coordinates: 0. Sample overlap 0001 799, 0002 353. Organic vs mineral horizon: 7 studies. Pairing is too weak for a paired depth contrast.
- AMF as the outcome of a land-use contrast: grassland median AMF share is very small, and zero shares are common (20.8% in grassland vs cropland; 45.3% in forest vs grassland). ITS is a weak detector of arbuscular mycorrhizal fungi.

## Recommendation

Start hyphae-2026-0003 with candidate 1, the within-study forest soil pH gradient versus the ECM:saprotroph log-ratio. It has the most studies among within-study designs that are not dominated by prior cohorts (80 studies, 11,287 samples), study-measured pH is already in the metadata, the pH method does not change within a study, zero log-ratios are uncommon (2.7%), and sample overlap with 0001 or 0002 is 2,651 of 11,287 (23.5%). Pre-specify the coordinate rule for the 13 studies with fewer than 5 coordinates, the log-ratio plus component-share sensitivities, and the overlap statement.

Candidate 2 is the fallback if the PI prefers a climate gradient. Candidate 3 is feasible but small and mostly reuses 0001 studies. Candidate C ranks last.
