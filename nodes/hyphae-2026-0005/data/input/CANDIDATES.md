# hyphae-2026-0005 candidate shortlist

Prepared by Hyphae Literature & Data, 2026-12-31 (Europe/Prague). Screening only. Nothing committed, no PR opened.

Scoring order: feasibility first, value second. Scores are 1–5. Counts are live recomputations from the staged files. Updated on 2026-12-31 (Europe/Prague) with the two follow-up sections below. The seasonal candidate now fails the study-count constraint, and the bio15 associations for candidate 1 do not survive correction across all original moderator tests. Nothing committed, no PR opened.

A screening signal is flagged as a foregone conclusion when about 85% or more of studies agree in direction.

## Sources and prior cohorts

- `vassishap/hyphae-discovery`: PR #15 (Node hyphae-2026-0004, root vs soil rarefied genus richness) is **MERGED**, merged by vassishap at 2026-12-31 09:10 Europe/Prague (08:10:49Z). Merge commit and current main: `37d169ddbcf55ccfb0a19c867d451ded6fbe4eec8876c2fc084e0a3acae06d8f`. `nodes/` on main contains hyphae-2026-0000-example and hyphae-2026-0001 through hyphae-2026-0004. **No pull request is open.**
- 0001 cohort: 7,879 samples, 27 studies, 6,136 coordinates.
- 0002 cohort: 6,444 samples, 25 studies, 5,393 coordinates.
- 0003 primary cohort (`pass_primary_coord_rule` = true): 10,237 samples, 67 studies, 5,949 coordinates.
- 0004 cohort: `/workspace/hyphae-discovery-0004/nodes/hyphae-2026-0004/data/input/root_soil_richness_samples.parquet`, SHA-256 `af2a9e52c6ab1f81f848225ff673a481adf2c9faeaa498a594f0ec5fc05ac03e`. The same SHA-256 was read from the file on main after the merge. **Read from the file: 6,423 samples, 58 studies, 1,375 coordinates** (soil arm 3,328, root arm 3,095). This matches the earlier screening count of 6,423 samples / 58 studies. The Node's primary analysis uses 6,404 samples / 57 studies because `pass_primary_shared_coord` is false for 19 samples of one study that has no coordinate shared by both arms. The difference is the declared shared-coordinate rule, not a different cohort. Overlap below uses the full 6,423-sample file, which is the stricter choice.
- Union of 0001, 0002, 0003 primary and 0004: 22,591 samples, 144 studies, 11,555 coordinates.
- Coordinates are compared as float64 pairs (float-exact rule). Overlap is reported as samples / studies / coordinates.
- GlobalFungi 6 at commit `fca9c87d486f08a8969c8b6adcf824bf976b0b87`. Genus counts use the combined ITS1+ITS2 genus table. `all_other_fungal_sequences` and genus labels containing "incertae sedis" are excluded from composition and richness. FungalTraits_1.2 read as cp1252; duplicate rule applied (Adelolecia, Echinoascotheca, Phialophoropsis deduplicated; Campanulospora, Caudospora, Paranectriella flagged ambiguous; diacritic variants mapped as in the 0004 build).
- CHELSA v2.1 bio1 (scale 0.1, offset −273.15), bio12 and bio15 (scale 0.1). SoilGrids v2 pH was not used in the original 0005 screening; it was added as an additional moderator in the follow-up.
- Common filters unless stated: `manipulated` = NO, genus-assigned reads >= 1,000, at least 5 samples in each arm within a study.

## Metadata columns checked

The metadata table has 60 columns: sample_ID, paper_ID, paper_title, paper_year, paper_authors, paper_journal, paper_doi, paper_sample_name, latitude, longitude, elevation_study, continent, country, location, year_of_sampling_from, year_of_sampling_to, month_of_sampling, day_of_sampling, sample_type, sample_type_specification, environment_type, ecosystem_classification, dominant_plant_species, other_plant_species, manipulated, experimental_manipulation_type, experimental_manipulation_direction, experimental_manipulation_vegetation, experimental_manipulation_duration, experimental_manipulation_frequency, experimental_manipulation_application_detail, experimental_manipulation_intensity, pH, pH_method, organic_matter_content, organic_C_content, total_N_content, total_Ca, total_P, total_K, MAT_study, MAP_study, area_GPS, area_sampled, number_of_subsamples, sampling_info, sample_depth, sample_info, DNA_extraction_sample_mass, DNA_extraction_size, DNA_extraction_method, barcoding_region, PCR_primers, PCR_primers_sequence, sequencing_platform, ITS1_extracted, ITS2_extracted, ITS_total, date_added, submitted_by.

- Date fields: `year_of_sampling_from` and `year_of_sampling_to` (NA for 602 samples), `month_of_sampling` (NA for 13,227; values are single months, including 127 lowercase "october", and ranges such as "June to August"), `day_of_sampling` (NA for 61,118). There is no column named sampling_year, month or date.
- Treatment fields: `manipulated` is YES for 2,585 samples in 58 studies. All seven `experimental_manipulation_*` columns are NA for all 121,054 samples, including every manipulated sample. The treatment identity (warming, nitrogen, drought, fire, harvest) is therefore not coded. Disturbance words in free-text fields are not a treatment code, and many keyword hits have `manipulated` = NO.
- `dominant_plant_species` is NA for 48,004 samples. No approved dataset maps plant species to host mycorrhizal type, so host mycorrhizal type cannot be derived without external data.

## Follow-up 2026-12-31: revised seasonal analysis (candidate 3)

This section supersedes the original seasonal design and screening results. The original counts below are retained only as a record.

**Primary seasonal rule.** Unmanipulated soil and topsoil samples, as in the original candidate 3, with at least 1,000 genus-assigned reads. Northern Hemisphere (latitude >= 0): warm = June, July, August; cool = December, January, February. Southern Hemisphere (latitude < 0): warm = December, January, February; cool = June, July, August. March–May and September–November are not used.

**Months.** Only a `month_of_sampling` value consisting of one English month name is used. Month ranges, multi-month strings and missing values are excluded. Matching is case-insensitive, so the single-month value "october" is recognized; restricting to capitalized month names gives the same results, because October is not one of the six seasonal months.

**Tropics.** Exclude coordinates with |latitude| < 23.44°. Tropical seasonality is often defined by wet and dry seasons, and the sign of latitude reverses the warm and cool labels between nearby sites on opposite sides of the equator. This also excludes the equator.

**Matching.** Pair samples within the same study, the same float-exact coordinate and the same calendar year. Each sample must have a four-digit year with `year_of_sampling_from` = `year_of_sampling_to`, and both arms must have that year. In the Southern Hemisphere, the warm arm of a calendar year therefore combines January–February with December of that same year; it is not a single summer spanning two calendar years. The literal calendar-year requirement is applied.

**Eligibility.** Retain only coordinate-year units containing both seasons. Count only samples in those units toward the minimum of 5 samples per arm per study. Rule (a): at least 5 distinct shared coordinates per study. Rule (b): at least 1 distinct shared coordinate per study.

**Rarefaction.** Each sample is rarefied to 1,000 reads after removing incertae sedis labels, mean of 10 draws, with a deterministic per-sample seed derived from 20260005 and the sample ID. Samples with fewer than 1,000 such clean reads were removed before pairing, because they cannot be rarefied under this plan. If those samples are retained until eligibility is assessed, rule (a) still has 6 studies (but 465 samples and 49 coordinates, of which 19 samples lack 1,000 clean reads) and rule (b) still has 10 studies (752 samples and 58 coordinates, of which 23 samples lack 1,000 clean reads).

**Aggregation.** For each coordinate-year, the difference is median warm rarefied richness minus median cool rarefied richness. If a coordinate has several paired years, the coordinate difference is the median across years. The study contrast is the median across coordinates. Rule (b) contains 60 coordinate-years at 55 coordinates; rule (a) contains 48 coordinate-years at 46 coordinates. No coordinate is shared by more than one paper.

| Rule / sensitivity | Studies | Samples (warm / cool) | Coordinates | Overlap 0001 samples / studies | Overlap 0002 samples / studies | Overlap 0003 samples / studies | Overlap 0004 samples / studies | Union samples / studies |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Primary (a): >= 5 shared coordinates | 6 | 440 (223 / 217) | 46 | 0 / 1 | 0 / 1 | 0 / 1 | 0 / 0 | 0 / 1 |
| Primary (b): >= 1 shared coordinate | 10 | 723 (327 / 396) | 55 | 0 / 1 | 0 / 1 | 0 / 1 | 0 / 0 | 0 / 1 |
| Include tropics (a) | 6 | 440 (223 / 217) | 46 | 0 / 1 | 0 / 1 | 0 / 1 | 0 / 0 | 0 / 1 |
| Include tropics (b) | 12 | 767 (349 / 418) | 57 | 0 / 1 | 0 / 1 | 0 / 1 | 0 / 0 | 0 / 1 |
| Diagnostic: ignore year matching (a) | 8 | 793 (452 / 341) | 64 | 0 / 1 | 0 / 1 | 40 / 2 | 0 / 0 | 40 / 2 |
| Diagnostic: ignore year matching (b) | 13 | 1,257 (572 / 685) | 74 | 0 / 1 | 0 / 1 | 40 / 2 | 0 / 0 | 40 / 2 |

All overlap sample counts under the primary rule are zero. The one overlapping study shared with each of 0001, 0002 and 0003 contributed different samples to those Nodes. The number of overlapping coordinates is also zero under the primary rule; in the diagnostic without year matching, 8 coordinates overlap with 0003.

The resulting primary samples are all labelled `soil`. Restricting to soil only, or requiring the two arms to have the same sample type, gives identical results.

**SCREENING ONLY: rarefied genus richness at 1,000 reads.**

| Rule / sensitivity | Warm > cool | Warm < cool | Ties | Median warm − cool (genera) | Wilcoxon W | Two-sided p |
|---|---:|---:|---:|---:|---:|---:|
| Primary (a): >= 5 shared coordinates | 2 / 6 | 4 / 6 | 0 | −1.2375 | 8 | 0.6875 |
| Primary (b): >= 1 shared coordinate | 5 / 10 | 5 / 10 | 0 | +0.0625 | 26 | 0.9219 |
| Include tropics (a) | 2 / 6 | 4 / 6 | 0 | −1.2375 | 8 | 0.6875 |
| Include tropics (b) | 6 / 12 | 6 / 12 | 0 | +0.0625 | 35 | 0.7910 |
| Diagnostic: ignore year matching (a) | 3 / 8 | 5 / 8 | 0 | −0.9500 | 13 | 0.5469 |
| Diagnostic: ignore year matching (b) | 7 / 13 | 6 / 13 | 0 | +0.9250 | 44 | 0.9460 |

**SCREENING ONLY: per-study results under rule (b).**

| Study | Coordinates | Coordinate-years | Warm samples | Cool samples | Warm − cool rarefied richness | In rule (a) |
|---|---:|---:|---:|---:|---:|---|
| Bissett_AAAA_2016 | 6 | 6 | 12 | 12 | −1.500 | yes |
| Carson_2019_B39C | 5 | 5 | 14 | 8 | −3.350 | yes |
| Fischer_2023_BLL | 4 | 4 | 54 | 121 | +1.425 | no |
| Fujita_2024_CAH | 12 | 14 | 128 | 131 | −0.975 | yes |
| Guo_2022_XR | 1 | 1 | 9 | 17 | −10.700 | no |
| Han_2021_LF | 5 | 5 | 15 | 15 | +12.800 | yes |
| Hughes_2020_CXZ | 9 | 9 | 18 | 15 | −4.000 | yes |
| PulidoChavez_2023_ATO | 9 | 9 | 36 | 36 | +1.100 | yes |
| Shigyo_2019_5B19 | 3 | 6 | 36 | 36 | +3.800 | no |
| Voriskova_2014_7B88 | 1 | 1 | 5 | 5 | +8.800 | no |

**Secondary CHELSA rule: not computed.** Only CHELSA bio1, bio12 and bio15 are staged. HEAD requests for bio10 and bio11 at the registered CHELSA source returned HTTP 403. Bio10 and bio11 also give the mean temperature of the warmest and coldest quarters, not which months form those quarters; defining the months at each coordinate would require monthly CHELSA temperature layers.

**Conclusion.** The revised seasonal design does **not** meet the requirement of roughly 15 studies: it has 6 studies under rule (a) and 10 under rule (b). Including tropical coordinates gives 6 and 12 studies. Removing the same-year requirement still gives only 8 and 13 studies under the three-month seasonal definition. The study-count constraint now **FAILS**. The earlier 17-study count used six-month seasons and did not require the same year.

## Follow-up 2026-12-31: disclosure of moderator screening (candidate 1)

All values in this section are **SCREENING ONLY**. The audit covered the 0005 screening transcript and the scripts in `/workspace/hld1`, `/workspace/hld2`, `/workspace/hld3`, `/workspace/hld3-mort`, `/workspace/hld4` and `/workspace/hld5`.

**Original screening.** The first moderator batch (`/workspace/hld5/moder2.py`) tested CHELSA bio1, bio12 and bio15 together for six designs/outcomes: 18 Spearman tests, including 3 for candidate 1. Bio1 and bio12 were therefore screened in the same batch as bio15, not in an earlier separate analysis. A later script (`extra.py`) tested bio15 and bio1 for root vs soil: 2 tests. After bio15 emerged, `rhbc.py` tested bio15 only on rarefied Bray–Curtis and rarefied excess Bray–Curtis for candidate 1: 2 tests. **Total originally run: 22 moderator tests, of which 5 concerned candidate 1.** Two earlier script runs did not add tests: `moder.py` only defined extraction functions and inspected raster metadata, and the first run of `moder2.py` stopped before any test because of a misspelled input filename.

Before this follow-up, the following were **not computed** as moderators of candidate 1: SoilGrids pH or any other SoilGrids variable, GlobalFungi reported pH, latitude, absolute latitude, sequencing-depth ratio, and number of shared coordinates. CHELSA bio1 and bio12 were not computed for the rarefied or excess versions. Aitchison distances were calculated for sample-type pairs, but no moderator test used them. Environment type was summarized descriptively for rhizosphere vs soil (median raw Bray–Curtis by environment); no statistical environment test was run. No Bray–Curtis moderator tests were found in the earlier Node scans.

Cells below labelled "original" are the results recorded during the original screening. Cells labelled "afterwards" were computed only for this follow-up. Excess Bray–Curtis is the study's median rarefied rhizosphere–soil Bray–Curtis minus the median rarefied Bray–Curtis between soil communities at different shared coordinates of that study; it is available for 20 studies.

| Moderator | Raw Bray–Curtis | Rarefied Bray–Curtis | Rarefied excess Bray–Curtis |
|---|---|---|---|
| CHELSA bio1 | original: rho +0.029; p = 0.8631; n = 39 | afterwards: rho +0.002; p = 0.9922; n = 39 | afterwards: rho +0.347; p = 0.1334; n = 20 |
| CHELSA bio12 | original: rho −0.183; p = 0.2643; n = 39 | afterwards: rho −0.243; p = 0.1358; n = 39 | afterwards: rho −0.236; p = 0.3163; n = 20 |
| CHELSA bio15 | original: rho +0.377; p = 0.0179; n = 39 | original: rho +0.411; p = 0.0093; n = 39 | original: rho +0.241; p = 0.3069; n = 20 |
| SoilGrids pH 0–5 cm | afterwards: rho +0.254; p = 0.1353; n = 36 | afterwards: rho +0.247; p = 0.1459; n = 36 | afterwards: rho +0.429; p = 0.0593; n = 20 |
| GlobalFungi reported pH | afterwards: rho +0.023; p = 0.9165; n = 24 | afterwards: rho +0.032; p = 0.8814; n = 24 | afterwards: rho +0.350; p = 0.2652; n = 12 |
| Latitude | afterwards: rho −0.062; p = 0.7089; n = 39 | afterwards: rho −0.040; p = 0.8095; n = 39 | afterwards: rho −0.005; p = 0.9849; n = 20 |
| Absolute latitude | afterwards: rho −0.022; p = 0.8959; n = 39 | afterwards: rho +0.006; p = 0.9717; n = 39 | afterwards: rho −0.153; p = 0.5185; n = 20 |
| Log depth ratio (rhizosphere/soil) | afterwards: rho +0.351; p = 0.0286; n = 39 | afterwards: rho +0.346; p = 0.0311; n = 39 | afterwards: rho +0.344; p = 0.1371; n = 20 |
| Number of shared coordinates | afterwards: rho −0.060; p = 0.7185; n = 39 | afterwards: rho −0.020; p = 0.9051; n = 39 | afterwards: rho +0.320; p = 0.1684; n = 20 |

Moderators are study medians across shared coordinates. Reported pH uses numeric values only. SoilGrids pH was available for 36 studies; the three studies without a SoilGrids value are Fu_2019_IH, Zhuang_2020_MG and Ruan_2019_C8F6. Missing local SoilGrids tiles were read from the ISRIC source listed in the registry. Values for 77 coordinate records present in previous Node cohorts matched exactly.

**All 22 original moderator tests, in execution order.**

| Design | Outcome | Moderator | Spearman rho | p | n studies |
|---|---|---|---:|---:|---:|
| rhizosphere soil vs soil | raw BC | CHELSA bio1 | +0.029 | 0.8631 | 39 |
| rhizosphere soil vs soil | raw BC | CHELSA bio12 | −0.183 | 0.2643 | 39 |
| rhizosphere soil vs soil | raw BC | CHELSA bio15 | +0.377 | 0.0179 | 39 |
| root vs rhizosphere soil | raw BC | CHELSA bio1 | −0.198 | 0.3434 | 25 |
| root vs rhizosphere soil | raw BC | CHELSA bio12 | −0.012 | 0.9534 | 25 |
| root vs rhizosphere soil | raw BC | CHELSA bio15 | −0.112 | 0.5929 | 25 |
| shoot vs soil | raw BC | CHELSA bio1 | −0.083 | 0.7199 | 21 |
| shoot vs soil | raw BC | CHELSA bio12 | −0.217 | 0.3450 | 21 |
| shoot vs soil | raw BC | CHELSA bio15 | −0.377 | 0.0923 | 21 |
| root vs shoot | raw BC | CHELSA bio1 | −0.312 | 0.1212 | 26 |
| root vs shoot | raw BC | CHELSA bio12 | −0.172 | 0.4009 | 26 |
| root vs shoot | raw BC | CHELSA bio15 | −0.258 | 0.2035 | 26 |
| seasonal | raw BC | CHELSA bio1 | −0.157 | 0.5477 | 17 |
| seasonal | raw BC | CHELSA bio12 | −0.091 | 0.7292 | 17 |
| seasonal | raw BC | CHELSA bio15 | −0.064 | 0.8079 | 17 |
| seasonal | observed richness difference | CHELSA bio1 | +0.048 | 0.8550 | 17 |
| seasonal | observed richness difference | CHELSA bio12 | +0.064 | 0.8074 | 17 |
| seasonal | observed richness difference | CHELSA bio15 | −0.006 | 0.9813 | 17 |
| root vs soil | raw BC | CHELSA bio15 | −0.071 | 0.6002 | 57 |
| root vs soil | raw BC | CHELSA bio1 | +0.045 | 0.7382 | 57 |
| rhizosphere soil vs soil | rarefied BC | CHELSA bio15 | +0.411 | 0.0093 | 39 |
| rhizosphere soil vs soil | rarefied excess BC | CHELSA bio15 | +0.241 | 0.3069 | 20 |

**Multiple-testing correction.** The corrections below use the originally recorded p-values. The raw Bray–Curtis association does **not** remain significant at 0.05 under any of these corrections. The originally recorded rarefied association remains just below 0.05 only when correcting across the 5 candidate 1 tests (0.0466). Across all 22 original moderator tests, neither association remains significant.

| Correction family | Tests | bio15 raw BC: Bonferroni / Holm | bio15 rarefied BC: Bonferroni / Holm |
|---|---:|---:|---:|
| Candidate 1, initial raw Bray–Curtis moderators | 3 | 0.0538 / 0.0538 | not run in this batch |
| Candidate 1, all original tests | 5 | 0.0897 / 0.0717 | 0.0466 / 0.0466 |
| All designs, first moderator batch | 18 | 0.3229 / 0.3229 | not run in this batch |
| All designs, all original moderator tests | 22 | 0.3946 / 0.3767 | 0.2049 / 0.2049 |
| Original tests plus tests computed afterwards | 47 | 0.8431 / 0.8251 | 0.4377 / 0.4377 |

**Reproducibility note.** The original rarefaction script used a fixed random seed but iterated over a Python set of sample IDs. Set iteration order can change between Python processes, which likely explains why rerunning it with the same seed did not reproduce exactly the same result. A rerun for this follow-up gave rarefied Bray–Curtis vs bio15 rho +0.407, p = 0.0102 (n = 39), compared with the originally recorded rho +0.411, p = 0.0093. The raw results and the excess result agreed with the recorded output. This rerun is not counted as a separate screening decision, but the revised Node protocol should use sorted samples or per-sample seeds, as done in the revised seasonal analysis.

**Tests computed afterwards.** For candidate 1, 22 additional Spearman tests and 3 Kruskal–Wallis tests of environment type were computed now. Including the 22 original tests gives 47 tests. The original descriptive environment summary is the reason environment was added here.

| Outcome | Test | H | p | n studies | Environment groups |
|---|---|---:|---:|---:|---:|
| raw BC | Kruskal–Wallis, afterwards | 8.064 | 0.3270 | 39 | 8 |
| rarefied BC | Kruskal–Wallis, afterwards | 7.189 | 0.4095 | 39 | 8 |
| rarefied excess BC | Kruskal–Wallis, afterwards | 2.814 | 0.5894 | 20 | 5 |

The following internally consistent table uses one rerun of the original rarefied analysis plus the new tests, so every rarefied column is based on the same draws. Only the bio15 rarefied and excess values in this table repeat an original test; the raw bio1, bio12 and bio15 values repeat original tests. Holm is across all 47 tests in this current run.

| Moderator | Raw Bray–Curtis | Rarefied Bray–Curtis | Rarefied excess Bray–Curtis |
|---|---|---|---|
| CHELSA bio1 | +0.029 (p 0.8631; Holm 1.0000) | +0.002 (p 0.9922; Holm 1.0000) | +0.347 (p 0.1334; Holm 1.0000) |
| CHELSA bio12 | −0.183 (p 0.2643; Holm 1.0000) | −0.243 (p 0.1358; Holm 1.0000) | −0.236 (p 0.3163; Holm 1.0000) |
| CHELSA bio15 | +0.377 (p 0.0179; Holm 0.8251) | +0.407 (p 0.0102; Holm 0.4777) | +0.241 (p 0.3069; Holm 1.0000) |
| SoilGrids pH 0–5 cm | +0.254 (p 0.1353; Holm 1.0000) | +0.247 (p 0.1459; Holm 1.0000) | +0.429 (p 0.0593; Holm 1.0000) |
| GlobalFungi reported pH | +0.023 (p 0.9165; Holm 1.0000) | +0.032 (p 0.8814; Holm 1.0000) | +0.350 (p 0.2652; Holm 1.0000) |
| Latitude | −0.062 (p 0.7089; Holm 1.0000) | −0.040 (p 0.8095; Holm 1.0000) | −0.005 (p 0.9849; Holm 1.0000) |
| Absolute latitude | −0.022 (p 0.8959; Holm 1.0000) | +0.006 (p 0.9717; Holm 1.0000) | −0.153 (p 0.5185; Holm 1.0000) |
| Log depth ratio (rhizosphere/soil) | +0.351 (p 0.0286; Holm 1.0000) | +0.346 (p 0.0311; Holm 1.0000) | +0.344 (p 0.1371; Holm 1.0000) |
| Number of shared coordinates | −0.060 (p 0.7185; Holm 1.0000) | −0.020 (p 0.9051; Holm 1.0000) | +0.320 (p 0.1684; Holm 1.0000) |

No test among these is significant at 0.05 after Holm correction across all 47 tests. The depth-ratio association is a potential confounding signal, not a reason to change the outcome. Bio15 was selected because it had the smallest p-value among the screened moderators in the first batch. It should be described as a moderator chosen during screening, not as a moderator that was independent of screening. Candidate 1 remains computationally feasible, but its bio15 association is exploratory.

## Designs screened

| Design | Studies | Samples | Sample overlap with 0001–0004 | Decision |
|---|---:|---:|---:|---|
| Rhizosphere soil vs soil, composition and its moderators | 39 | 1,915 | 17.0% | shortlisted, rank 1; bio15 association exploratory |
| Root vs shoot, guild log-ratio or composition | 26 | 2,814 | 18.4% | shortlisted, rank 2 |
| Warm vs cool season at repeated soil coordinates (revised) | 10 (rule b); 6 (rule a) | 723; 440 | 0.0% | **FAIL**: fewer than ~15 studies; no longer shortlisted |
| Shoot vs soil, composition moderation | 21 | 2,550 | 18.7% | shortlisted, rank 4 |
| Root vs soil follow-up (composition or guild), 0004 samples | 57 | 6,404 | 100% | fails overlap; not distinct enough |
| Litter vs soil | 21 | 2,071 | 28.6% | fails overlap |
| Root vs rhizosphere soil | 25 | 3,568 | 8.9% | not shortlisted: several guild shifts >= 85%, one study dominates |
| Manipulated vs unmanipulated soil within study | 29 | 2,294 | 21.3% | fails overlap; treatment not coded |
| Deadwood vs soil | 5 | 333 | 17.4% | fails study-count constraint |

Pair counts are studies with at least 5 eligible samples in each arm and at least one exact coordinate shared by both arms. Sample counts are all eligible samples of those studies.

## Clustering rule for paired designs

1. The inference unit is the study.
2. Within a study, samples are aggregated by exact coordinate and arm.
3. The study value is the median, across coordinates that contain both arms, of the coordinate-level contrast or distance.
4. A study is eligible if each arm has at least 5 samples and at least one coordinate contains both arms.
5. Studies with fewer than 5 distinct coordinates stay in the primary analysis. A sensitivity analysis restricts to studies with at least 5 shared coordinates.
6. Coordinates shared by more than one paper are reported. Contrasts are computed within study, so shared coordinates do not merge studies.

Seasonal rule: superseded by the revised primary rule in "Follow-up 2026-12-31: revised seasonal analysis (candidate 3)". The original rule used May–October vs November–April, adapted by hemisphere, required at least 5 coordinates per study, and did not require the same year.

## Rarefaction plan

- Composition outcomes: each sample is rarefied to **1,000 genus-assigned reads**, mean of 10 draws, fixed seed, before coordinates and arms are pooled. Eligibility already requires at least 1,000 genus-assigned reads, so depth 1,000 loses no eligible sample.
- Richness outcomes: rarefied genus richness at 1,000 reads, mean of 10 draws.
- Sensitivity depths: 2,000 and 5,000.

| Design | Depth 1,000 studies / samples | Depth 2,000 | Depth 5,000 |
|---|---|---|---|
| rhizosphere soil vs soil | 39 / 1,915 | 38 / 1,874 | 34 / 1,681 |
| root vs shoot | 26 / 2,814 | 25 / 2,318 | 19 / 1,679 |
| shoot vs soil | 21 / 2,550 | 20 / 2,367 | 17 / 2,029 |
| warm vs cool season (original, superseded) | 17 / 3,696 | 16 studies | 12 studies |
| warm vs cool season (revised, rule b) | 10 / 723 | not computed | not computed |
| warm vs cool season (revised, rule a) | 6 / 440 | not computed | not computed |
| litter vs soil | 21 / 2,071 | 18 / 1,769 | 13 / 1,226 |
| root vs soil | 57 / 6,404 | 54 / 5,673 | 42 / 4,678 |

Seasonal depth 2,000 and 5,000 counts are studies that keep at least 5 warm/cool coordinates after dropping samples below the depth.

## Ranked candidates

### 1. Rhizosphere soil vs soil: moderators of coordinate-paired community dissimilarity

Feasibility: 4/5. Value: 4/5.

**(a) Hypothesis and primary test.** Within studies, the coordinate-paired Bray–Curtis dissimilarity between rhizosphere soil and soil fungal communities varies with precipitation seasonality. Two-sided. Primary outcome: for each study, the median across shared coordinates of the Bray–Curtis dissimilarity between the rarefied, pooled rhizosphere samples and the rarefied, pooled soil samples at that coordinate. Primary moderator: study median CHELSA v2.1 bio15. Primary test: Spearman correlation across studies, two-sided, with a study-level permutation p-value. Secondary moderators, declared in advance: CHELSA bio1, CHELSA bio12, environment type. The question is moderation, not whether rhizosphere and soil differ.

**(b) Live counts.**

- 39 studies, 1,915 samples (rhizosphere soil 1,035, soil 880). All 39 eligible studies have at least one shared coordinate.
- Arm sizes (rhizosphere, soil), sorted: (6, 6), (6, 6), (6, 6), (8, 6), (8, 63), (9, 8), (9, 9), (10, 6), (11, 8), (12, 12), (14, 15), (15, 10), (15, 25), (16, 16), (16, 16), (16, 16), (18, 17), (18, 18), (18, 18), (19, 18), (20, 10), (20, 20), (20, 20), (24, 24), (27, 27), (28, 7), (28, 8), (28, 27), (30, 30), (33, 35), (36, 53), (38, 39), (39, 39), (42, 7), (45, 45), (54, 54), (60, 60), (70, 28), (143, 48).
- Shared coordinates per study: median 2; 12 studies have at least 5. Distinct coordinates per study: median 2; 27 studies have fewer than 5.
- Coordinates: 288. Coordinates shared by more than one paper: 0.
- Overlap 0001: samples 19, studies 2, coordinates 5.
- Overlap 0002: samples 0, studies 0, coordinates 0.
- Overlap 0003 primary: samples 27, studies 1, coordinates 28.
- Overlap 0004: samples 306, studies 16, coordinates 74.
- Overlap union of 0001–0004: samples 325 (17.0%), studies 18, coordinates 79. Using the full 80-study 0003 file: 325 (17.0%).
- Environment: cropland 851, forest 468, grassland 171, shrubland 151, wetland 145, desert 68, anthropogenic 49, mangrove 12.
- Marker: ITS2 1,077, ITS1 653, ITSboth 185. Studies with more than one barcoding region: 0.
- Rarefaction survival: 1,000 keeps 39 / 1,915; 2,000 keeps 38 / 1,874; 5,000 keeps 34 / 1,681.

**(c) Confounders and falsification checks.** Rhizosphere definitions differ (adhering soil, pellet, whole root system). Sequencing depth differs modestly: the coordinate-paired assigned-depth difference (rhizosphere minus soil) is positive in 22 studies and negative in 17, median +1,026.5 reads. Cropland dominates. Falsification checks: rarefied versus unrarefied Bray–Curtis; Aitchison distance; studies with at least 5 shared coordinates; environment strata; marker strata; a within-study spatial baseline (soil versus soil at different coordinates of the same study); leave-one-study-out; depth difference as a covariate.

**(d) Biggest reviewer risk.** Lv et al. 2023 is a global meta-analysis of rhizosphere effects and says community structure was among the outcomes, with magnitudes varying by biome, plant functional type and mycorrhizal type. It is not an ITS genus-level, within-study, coordinate-paired fungal synthesis, but a reviewer can call the topic already covered. This can be reduced up front by framing the Node as fungal genus composition from one database, with a declared coordinate pairing and a climate moderator disclosed as having been selected during screening, and by citing Lv et al. A second risk is the spatial baseline: in the 20 studies with at least two shared coordinates, the rhizosphere–soil Bray–Curtis at the same coordinate is lower than the soil–soil Bray–Curtis between different coordinates in 17 studies (median difference −0.22). The rhizosphere effect on composition is therefore modest relative to spatial turnover, and the excess dissimilarity is not clearly related to bio15 (rho +0.241, p = 0.31, 20 studies). Pre-specify the baseline comparison as a falsification check. A third risk is that 27 studies have fewer than 5 distinct coordinates, so the declared clustering rule must be stated in the protocol.

**(e) Duplicate-literature check.** Crossref-verified: Lv et al. 2023, Global magnitude of rhizosphere effects on soil microbial communities and carbon cycling in natural terrestrial ecosystems, Science of the Total Environment 856, [10.1016/j.scitotenv.2022.158961](https://doi.org/10.1016/j.scitotenv.2022.158961). Ling et al. 2022, Rhizosphere bacteriome structure and functions, Nature Communications 13, [10.1038/s41467-022-28448-9](https://doi.org/10.1038/s41467-022-28448-9), is a global paired synthesis of bacteria (16S), not fungi. No global synthesis of within-study, coordinate-paired rhizosphere versus soil fungal community dissimilarity and its climatic moderators was found. The search was not exhaustive.

**(f) SCREENING ONLY.** Unrarefied Bray–Curtis, study median: median 0.429, IQR 0.337–0.533. Association with study bio15: Spearman rho +0.377, p = 0.018 (39 studies). After rarefaction to 1,000 reads: rho +0.411, p = 0.009. bio1 rho +0.029, p = 0.86; bio12 rho −0.183, p = 0.26. Guild log-ratio shifts (rhizosphere minus soil) agree in at most 64% of studies (animal parasite 25 of 39). The earlier 0004 screening of rarefied richness for this pair was 18 positive and 21 negative of 39. No directional signal reaches the 85% foregone-conclusion threshold. The moderation signal is moderate, not decisive. **Update:** neither bio15 association remains significant after Bonferroni or Holm correction across all 22 original moderator tests; see the moderator disclosure above.

**Hard constraints.** Studies >= ~15: PASS (39). Sample overlap <= ~20%: PASS (17.0%). Coordinate rule: PASS under the declared paired-coordinate rule (12 studies have >= 5 shared coordinates). Rarefaction planned: PASS (depth 1,000, 39 studies / 1,915 samples). Not already published as a global synthesis of this exact question: PASS, with the caveat that Lv et al. 2023 is a related global rhizosphere meta-analysis.

### 2. Root vs shoot: guild composition within studies

Feasibility: 3/5. Value: 3/5.

**(a) Hypothesis and primary test.** Within studies, the coordinate-paired difference in the foliar-endophyte log-ratio (root minus shoot) differs from zero. Two-sided. Log-ratio: log((guild reads + 0.5) / (other genus reads + 0.5)), computed on rarefied counts pooled by coordinate and arm. Primary test: study contrast = median across shared coordinates of the arm difference; two-sided Wilcoxon signed-rank test across studies, Hodges–Lehmann estimate and confidence interval. Foliar endophyte is chosen because it is a guild not used as a primary outcome in 0001–0004 and because its direction is not obvious a priori. Root endophyte is a secondary outcome.

**(b) Live counts.**

- 26 studies, 2,814 samples (root 1,107, shoot 1,707). All 26 have at least one shared coordinate.
- Arm sizes (root, shoot), sorted: (5, 15), (6, 6), (6, 17), (8, 11), (8, 28), (10, 10), (14, 64), (17, 12), (21, 15), (22, 7), (24, 45), (28, 42), (39, 106), (40, 108), (40, 118), (40, 147), (43, 5), (48, 66), (55, 158), (63, 168), (77, 43), (79, 90), (98, 186), (100, 9), (105, 122), (111, 109).
- Shared coordinates per study: median 2.5; 10 studies have at least 5. Distinct coordinates: median 2.5; 15 studies have fewer than 5.
- Coordinates: 239. Coordinates shared by more than one paper: 4, covering 125 samples.
- Overlap 0001: 0 / 0 / 0. Overlap 0002: 0 / 0 / 0. Overlap 0003 primary: samples 0, studies 1, coordinates 48. Overlap 0004: samples 518, studies 13, coordinates 115.
- Overlap union of 0001–0004: samples 518 (18.4%), studies 13, coordinates 115.
- Environment: forest 929, grassland 660, aquatic 473, cropland 372, mangrove 148, wetland 145, woodland 48, shrubland 20, desert 19.
- Marker: ITS2 1,507, ITS1 987, ITSboth 320. Studies with more than one barcoding region: 0.
- Rarefaction survival: 1,000 keeps 26 / 2,814; 2,000 keeps 25 / 2,318; 5,000 keeps 19 / 1,679.
- Shoot specifications include leaves, seeds and stems; root specifications include fine roots, root sapwood and pneumatophores.

**(c) Confounders and falsification checks.** Compartment definitions are heterogeneous. Surface washing differs among studies. Aquatic and mangrove roots are not comparable to terrestrial roots. Falsification checks: rarefaction depths; Aitchison and Bray–Curtis distances as descriptive context; exclusion of aquatic and mangrove samples; studies with at least 5 shared coordinates; leave-one-study-out; exclusion of seeds and stems from the shoot arm.

**(d) Biggest reviewer risk.** Overlap is 18.4%, close to the 20% limit, and 13 of the overlapping studies are 0004 studies. Shoot mixes leaves, seeds and stems. The foliar-endophyte assignment depends on FungalTraits primary lifestyle, which is sparse for this guild. Fix the compartment definition up front by restricting shoot to leaf and needle specifications in a declared sensitivity analysis, and report the overlap.

**(e) Duplicate-literature check.** Qian et al. 2019, Leaf and Root Endospheres Harbor Lower Fungal Diversity and Less Complex Fungal Co-occurrence Patterns Than Rhizosphere, Frontiers in Microbiology, [10.3389/fmicb.2019.01015](https://doi.org/10.3389/fmicb.2019.01015), is a single-species comparison. No global synthesis of within-study root versus shoot fungal guild composition was found. Search not exhaustive.

**(f) SCREENING ONLY.** Unrarefied coordinate-paired log-ratio, root minus shoot: foliar endophyte higher in roots in 8 studies and lower in 18 (69% agreement), median −1.099. Root endophyte higher in roots in 21 of 26 (81%). Soil saprotroph higher in roots in 21 of 26 (81%). Bray–Curtis median 0.833. bio15 vs Bray–Curtis rho −0.258, p = 0.20. The primary foliar-endophyte contrast is below the 85% threshold. The secondary guilds at 81% are close to it and should not be promoted to the primary outcome.

**Hard constraints.** Studies: PASS (26). Overlap: PASS (18.4%), narrow margin. Coordinate rule: PASS under the declared rule. Rarefaction: PASS (26 / 2,814 at 1,000). Literature: PASS, search not exhaustive.

### 3. Warm vs cool season at repeated soil coordinates

**Superseded. Current status: FAIL.** The revised same-year, three-month seasonal design has 6 studies under rule (a) and 10 under rule (b). Current feasibility: 1/5. Value: 4/5. The remainder of this subsection records the original screening and must not be used as the current design.


Feasibility: 3/5. Value: 4/5.

**(a) Hypothesis and primary test.** Within studies, the rarefied genus richness of soil differs between the warm season and the cool season at the same coordinate. Two-sided. Primary outcome: rarefied genus richness at 1,000 reads. Study contrast: median across coordinates sampled in both seasons of (median rarefied richness of warm-season samples minus median rarefied richness of cool-season samples). Primary test: two-sided Wilcoxon signed-rank test across studies. A declared secondary analysis tests whether the rarefied Bray–Curtis dissimilarity between seasons is associated with CHELSA bio15.

**(b) Live counts.**

- 17 studies, 3,696 samples at coordinates that have both seasons, 242 coordinates.
- Warm/cool coordinates per study: 5, 5, 5, 6, 6, 6, 8, 8, 8, 9, 9, 12, 14, 16, 32, 45, 48.
- Coordinates shared by more than one paper: 0.
- Overlap 0001: samples 71, studies 3, coordinates 30.
- Overlap 0002: samples 80, studies 4, coordinates 35.
- Overlap 0003 primary: samples 418, studies 5, coordinates 36.
- Overlap 0004: samples 0, studies 0, coordinates 0.
- Overlap union of 0001–0004: samples 489 (13.2%), studies 7, coordinates 63.
- Environment: cropland 2,416, forest 702, shrubland 330, grassland 204, woodland 44.
- Marker: ITS2 1,866, ITS1 1,562, ITSboth 268.
- Rarefaction survival: depth 1,000 keeps 17 studies; 2,000 keeps 16; 5,000 keeps 12.
- Eight studies have at least one warm/cool coordinate whose seasons do not share a sampling year: Mikryukov_2023_CEG (16 of 16), Tedersoo_2021_TJ (14 of 14), Zhang_2020_HZ (45 of 45), Fujita_2024_CAH (11 of 48), Glassman_2023_ASE (17 of 32), Saona_2025_CPM (1 of 8), Ricci_2025_CVS (5 of 5), Zifcakova_2016_4C03 (6 of 6). In the large survey studies, identical coordinates in different months may be different plots or different years, not repeated sampling of one plot.

**(c) Confounders and falsification checks.** Year is confounded with season in 8 studies. Month ranges are excluded. The warm/cool split is a coarse calendar rule. Cropland dominates the sample count. Falsification checks: restrict to coordinates whose seasons share a sampling year; rarefaction depths; Bray–Curtis between seasons; hemisphere-specific season assignment already included; leave-one-study-out; exclude studies with fewer than 5 same-year coordinates.

**(d) Biggest reviewer risk.** Repeated coordinates are not guaranteed to be repeated plots, and season is confounded with year in several studies. This can be partly fixed up front by requiring the same sampling year, but that restriction was not yet counted and may drop the study count below 15. Until that count is known, feasibility is limited.

**(e) Duplicate-literature check.** Local seasonal studies, Crossref-verified: Voříšková et al. 2014, Seasonal dynamics of fungal communities in a temperate oak forest soil, New Phytologist 201, [10.1111/nph.12481](https://doi.org/10.1111/nph.12481); Santalahti et al. 2016, Vertical and seasonal dynamics of fungal communities in boreal Scots pine forest soil, FEMS Microbiology Ecology 92, [10.1093/femsec/fiw170](https://doi.org/10.1093/femsec/fiw170); Shigyo et al. 2019, Seasonal Dynamics of Soil Fungal and Bacterial Communities in Cool-Temperate Montane Forests, Frontiers in Microbiology 10, [10.3389/fmicb.2019.01944](https://doi.org/10.3389/fmicb.2019.01944). These are single-region studies. No global synthesis of within-study seasonal fungal richness at repeated coordinates was found. Search not exhaustive.

**(f) SCREENING ONLY.** Rarefied richness at 1,000 reads, warm minus cool: 12 studies positive, 5 negative (71% agreement). Observed richness: 8 positive, 8 negative, 1 tie. Rarefied Bray–Curtis between seasons: study median 0.364, range 0.170–0.684. Association of seasonal Bray–Curtis with bio15: rho −0.064, p = 0.81. The richness direction is not a foregone conclusion, but the year confound means the screening contrast is not yet a clean seasonal contrast.

**Current hard constraints.** Studies: **FAIL** (6 under rule a; 10 under rule b). Sample overlap: PASS (0 samples under either rule). Coordinate rule: PASS, same study, exact coordinate and year. Rarefaction: PASS for the retained samples (depth 1,000; 440 samples under a, 723 under b).

**Original hard constraints (superseded).** Studies: PASS (17), narrow margin. Overlap: PASS (13.2%). Coordinate rule: PASS under the declared repeated-coordinate rule. Rarefaction: PASS (17 studies at 1,000). Literature: PASS, search not exhaustive. Design validity depends on the same-year restriction.

### 4. Shoot vs soil: moderators of coordinate-paired community dissimilarity

Feasibility: 3/5. Value: 3/5.

**(a) Hypothesis and primary test.** Within studies, the coordinate-paired Bray–Curtis dissimilarity between shoot and soil fungal communities varies with precipitation seasonality. Two-sided. Same primary test as candidate 1, with shoot as the first arm. Richness is not the primary outcome, because the 0004 screening found shoot richness lower than soil in 19 of 21 studies (90%).

**(b) Live counts.**

- 21 studies, 2,550 samples (shoot 1,706, soil 844). 21 of 22 eligible studies have a shared coordinate.
- Arm sizes (shoot, soil), sorted: (5, 45), (8, 10), (11, 8), (12, 18), (15, 8), (17, 18), (25, 23), (28, 5), (28, 9), (45, 12), (64, 32), (78, 66), (106, 39), (109, 112), (116, 41), (118, 40), (129, 81), (147, 49), (168, 20), (186, 99), (291, 109).
- Shared coordinates per study: median 3; 8 studies have at least 5. Distinct coordinates: median 3; 13 studies have fewer than 5.
- Coordinates: 329. Coordinates shared by more than one paper: 0.
- Overlap 0001: 0 / 0 / 0. Overlap 0002: 0 / 0 / 0. Overlap 0003 primary: samples 49, studies 1, coordinates 48. Overlap 0004: samples 477, studies 13, coordinates 115.
- Overlap union of 0001–0004: samples 477 (18.7%), studies 13, coordinates 115.
- Environment: forest 903, cropland 565, tundra 400, grassland 307, wetland 178, anthropogenic 128, woodland 50, desert 19.
- Marker: ITS2 1,490, ITS1 752, ITSboth 308.
- Rarefaction survival: 1,000 keeps 21 / 2,550; 2,000 keeps 20 / 2,367; 5,000 keeps 17 / 2,029.

**(c) Confounders and falsification checks.** Shoot includes leaves, seeds and stems. Surface washing differs. Falsification checks: rarefied Bray–Curtis; restriction to leaf specifications; studies with at least 5 shared coordinates; environment strata; leave-one-study-out.

**(d) Biggest reviewer risk.** Only 21 studies, overlap 18.7%, and shoot is heterogeneous. The moderation signal is weak. A leaf-only sensitivity should be declared up front.

**(e) Duplicate-literature check.** Qian et al. 2019 ([10.3389/fmicb.2019.01015](https://doi.org/10.3389/fmicb.2019.01015)) is a single-species compartment comparison. No global synthesis of within-study shoot versus soil fungal community dissimilarity was found. Search not exhaustive.

**(f) SCREENING ONLY.** Unrarefied Bray–Curtis median 0.907. Association with bio15: rho −0.377, p = 0.092 (21 studies). Guild log-ratios, shoot minus soil: ectomycorrhizal lower in shoots in 19 of 21 (90%), soil saprotroph lower in 19 of 21 (90%), root endophyte lower in 18 of 21 (86%). Those guild outcomes are flagged as foregone conclusions and are not proposed as the primary outcome. The dissimilarity-moderation question is not a directional agreement statistic and is not flagged, but its screening association is weak.

**Hard constraints.** Studies: PASS (21). Overlap: PASS (18.7%). Coordinate rule: PASS under the declared rule (8 studies have >= 5 shared coordinates). Rarefaction: PASS (21 / 2,550). Literature: PASS, search not exhaustive.

## Designs evaluated and not shortlisted

### Root vs soil follow-up: composition or guild turnover

The 0004 primary set is 57 studies and 6,404 samples. All of those samples are in the 0004 cohort, so sample overlap with 0001–0004 is 6,404 (100%), 57 studies, 1,373 coordinates. This fails the overlap constraint, because reusing 0004 samples counts as overlap.

SCREENING ONLY, unrarefied: study-median Bray–Curtis between root and soil, median 0.714, range 0.268–0.982. Association with bio15 rho −0.071, p = 0.60; with bio1 rho +0.045, p = 0.74. Guild log-ratio, root minus soil: soil saprotroph lower in roots in 47 of 57 (82%), mycoparasite lower in 46 of 57 (81%), wood saprotroph lower in 32 of 57 (56%). The composition question is scientifically different from richness, but the moderator associations are near zero and the sample reuse is complete. It is not distinct enough to justify a new Node on the same samples.

Host mycorrhizal type cannot be derived from `dominant_plant_species` without an external host-trait source, which is not an approved dataset.

### Litter vs soil

21 studies, 2,071 samples, all 21 with a shared coordinate. Overlap 0001: samples 0, studies 0, coordinates 1. Overlap 0002: 10 / 1 / 11. Overlap 0003 primary: 582 / 7 / 392. Overlap 0004: 107 / 2 / 106. Union: samples 592 (28.6%), studies 8, coordinates 403. Using the full 0003 file: 32.1%. FAIL overlap.

SCREENING ONLY: plant-pathogen log-ratio higher in litter in 21 of 21 studies; soil saprotroph lower in 20 of 21 (95%); ectomycorrhizal lower in 19 of 21 (90%); litter saprotroph higher in 19 of 21 (90%). Several guild outcomes are foregone conclusions even apart from overlap.

### Root vs rhizosphere soil

25 studies, 3,568 samples, overlap union 318 (8.9%), studies 16, coordinates 74. One study contributes 1,283 root and 1,249 rhizosphere samples. Shared coordinates per study: median 1; 6 studies have at least 5. SCREENING ONLY: soil saprotroph, mycoparasite and animal parasite log-ratios are lower in roots in 22 of 25 studies (88%). Flagged. Not shortlisted.

### Disturbance or management

No treatment column identifies the manipulation. `manipulated` = YES versus NO within study and soil, at least 5 samples in each arm: 29 studies, 2,294 samples, overlap 488 (21.3%), all of it with 0004 (4 studies, 8 coordinates). FAIL overlap, and the contrast mixes warming, nitrogen, drought and other treatments that cannot be separated from the metadata. Keyword searches of free text for burn, harvest, grazing and restoration do not define treatment arms.

### Deadwood vs soil

5 studies, 333 samples. FAIL study-count constraint.

## Recommendation

Candidate 1 remains the first choice, conditionally: within-study, coordinate-paired Bray–Curtis dissimilarity between rhizosphere soil and soil, with precipitation seasonality (CHELSA bio15) as the proposed moderator. Bio15 was chosen after screening and its association does not survive multiple-testing correction across all original moderator tests, so the Node should disclose that selection and treat the question as exploratory. It has 39 studies, 1,915 samples, 17.0% sample overlap with 0001–0004, no multi-paper coordinates, a rarefaction depth that loses no eligible samples, and a screening signal that is about moderation rather than a one-direction contrast. Declare the paired-coordinate rule, the rarefaction depth, the spatial baseline check, and the relationship to Lv et al. 2023 before analysis.

Candidate 2 is the next choice if a plant-compartment guild question is preferred, but its overlap margin is narrow and shoot is heterogeneous. Candidate 3 is no longer recommended: under the revised seasonal rule it has 6 studies with at least 5 shared coordinates and 10 studies with at least 1 shared coordinate. Candidate 4 is feasible but weakly supported by screening and close to the overlap limit.

The 0004 composition follow-up fails overlap at 100%. Litter vs soil still fails overlap at 28.6%. Disturbance contrasts cannot be defined from coded treatment fields and fail overlap at 21.3%.


## Between-study candidates

Added 2026-12-31 (Europe/Prague) for the between-study Node choice. Screening and feasibility only. No outcome–predictor association, correlation, model, or outcome distribution against a predictor was computed. Nothing committed, no PR opened.

### Determinism of the rarefied screening script

The earlier rarefied rhizosphere screening script, `/workspace/hld5/rhbc.py`, used one global `numpy.random.default_rng(20260005)` and drew rarefactions while iterating samples in an order taken from a set. Python randomizes string hashes per process (`PYTHONHASHSEED`), so set order, and therefore which random draws each sample received, changed between runs. Rerunning the original script gave different output files (SHA-256 `e28247bea12d6f4ca71af31b13246b8f616649fc1a2309c1781e749febb00dd3` and `e9afed9e80eb1acbcd85c9235c57827522e4e06f3e649960f09abe0cc1b03b3d`). With `PYTHONHASHSEED=0` fixed, two original runs matched each other.

Fix, saved as `/workspace/hld5/rhbc_deterministic.py` (SHA-256 `5cf5e0becebc7720df520db74fc708d7b1697d9bb6ba4cc2f08c64c1bea36fee`): each sample gets its own generator seeded from the first 8 bytes of SHA-256 of `20260005:sample_ID`; genus labels are sorted before the draw; studies, coordinates and sample IDs are sorted before iteration. Two runs, and a third with `PYTHONHASHSEED=7`, wrote byte-identical output, SHA-256 `60421443ed2b57dc656d694f66165056fa5e20c7af6f96b8ac484c1bde43597a` for all three. Determinism is confirmed. No new rhizosphere × bio15 outcome numbers are reported here.

### Common cohort rules

GlobalFungi 6 at commit `fca9c87d486f08a8969c8b6adcf824bf976b0b87`, combined ITS1+ITS2 genus table, FungalTraits_1.2 (cp1252, duplicate rule as above), CHELSA v2.1, SoilGrids v2 pH 0–5 cm. Filters: `manipulated` = NO, `sample_type` soil or topsoil, genus-assigned reads >= 1,000. Natural environments are forest, grassland, woodland, shrubland, tundra, desert, wetland and mangrove. Script: `/workspace/hld5/between_feasibility.py`.

CHELSA staged: bio1, bio12, bio15. On 2026-12-31, HEAD requests for bio2–bio11 and bio13–bio19 at the registry COG host `os.zhdk.cloud.switch.ch` returned HTTP 403, including bio15, which is already staged locally. No additional CHELSA variable was staged. SoilGrids: 895 tiles needed for these coordinates were missing locally and were downloaded from `https://files.isric.org/soilgrids/latest/data/phh2o/` into `/workspace/hld5/sg_tiles/`; 0 tiles failed. 534 of 22,435 coordinates fall outside SoilGrids coverage.

### Rejected on novelty

- Rarefied genus richness vs CHELSA climate: already addressed by Tedersoo et al. 2014 Science (10.1126/science.1256688), Větrovský et al. 2019 Nature Communications (10.1038/s41467-019-13164-8) and Mikryukov et al. 2023 Science Advances (10.1126/sciadv.adj8016).
- Plant-pathogen share vs temperature, or a latitudinal pathogen-share gradient driven by temperature: Delgado-Baquerizo et al. 2020 Nature Climate Change (10.1038/s41558-020-0759-3) reported that the proportion of soil-borne pathogens increases with warming at the global scale. Li et al. 2023 Nature Communications (10.1038/s41467-023-42142-4) mapped global phytopathogenic fungal diversity.
- bio15 and ECM exploration types (old candidate C): Guo et al. 2025 Geoderma (10.1016/j.geoderma.2025.117430).
- Guild climatic-tolerance breadth, mycorrhizal vs pathogenic: Větrovský et al. 2019 already states that mycorrhizal fungi appear to have narrower climatic tolerances than pathogenic fungi.

All DOIs above were checked against Crossref.

### Pre-declared split

File: `/workspace/hyphae-data/nodes/hyphae-2026-0005/between_study_split.csv`, SHA-256 `116f23c5bae106bef406e2cef0afd99a78aec1f296650ce66bf8f7d12d4bf065`. Regenerated independently, including under `PYTHONHASHSEED=3`, byte-identical.

Rule: studies are stratified by modal continent and modal marker. Within each stratum, studies are ordered by SHA-256 of `20260005:{candidate}:{paper_ID}`, and the first 30% (rounded, at least 1 and leaving at least 1 when the stratum has 2 or more studies) are discovery. The primary test is run only on the confirmation set. Discovery may be used only to fix model form, not to change the hypothesis.

### Candidate BS1 (recommended). Between-study ECM versus AMF read share and precipitation seasonality

A priori, before any outcome computation: Steidinger et al. 2019 Nature (10.1038/s41586-019-1128-0) found that ectomycorrhizal trees dominate forests where seasonally cold and dry climates inhibit decomposition, whereas arbuscular mycorrhizal trees dominate aseasonal warm tropical forests. Directional hypothesis: across studies, the ECM share of ECM+AMF genus-assigned reads increases with CHELSA bio15. Falsified if the confirmation-set association is absent or negative. Caveat: ITS recovers Glomeromycota poorly, so AMF reads are an incomplete measure; marker and primer controls are essential. This is fungal read share, not tree symbiotic status, and it is not ECM exploration type.

Feasibility, natural soils plus cropland and anthropogenic, land use as a covariate: 54,462 samples, 592 studies, 22,435 coordinates. Coverage: bio15, bio1, bio12, marker, primers, platform and continent 100%; SoilGrids pH 88.3%; reported pH 61.5%; sampling year 99.8%; `sample_depth` 92.4%. Marker samples: ITS2 24,891, ITSboth 15,889, ITS1 13,682. Platform: Illumina 34,731, PacBio 11,345, 454Roche 3,986, DNBSEQ-G400 3,671, IonTorrent 729. Continent: Asia 18,293, Europe 17,191, North America 10,513, Australia 3,136, Africa 2,500, South America 1,840, Antarctica 989. Primer pairs: 66; largest ITS9MUNngs/ITS4ngsUni 9,971, ITS1F/ITS2 7,261, gITS7ngs/ITS4ngsUni 5,538, ITS3/ITS4 5,487. Samples with any ECM reads 43,514; any AMF reads 22,320.

Study-level bio15: 592 studies have values. Within-study range median 0.7 (IQR 0 to 10.3); 216 studies have range 0, 150 have range >= 10. Study-median terciles, cuts 30.7 and 62.3: 198 / 197 / 197 studies. The gradient is therefore mostly between studies, which suits a between-study test.

Split: discovery 176 studies, 20,132 samples; confirmation 416 studies, 34,330 samples. Confirmation is well above 30 studies. Study-level platform, discovery vs confirmation: Illumina 135/329, 454Roche 25/50, PacBio 8/19, IonTorrent 7/17, DNBSEQ-G400 1/1. Sample-level platform is less balanced because a few studies are large: discovery ITSboth 10,252 and PacBio 6,982 samples, confirmation ITSboth 5,637 and PacBio 4,363. Marker studies, discovery vs confirmation: ITS2 85/201, ITS1 67/156, ITSboth 24/59. Continent studies: Asia 64/147, Europe 54/129, North America 31/76, South America 10/24, Australia 7/14, Africa 6/14, Antarctica 4/12.

Overlap with 0001–0004 (22,591 samples, 144 studies, 11,555 coordinates), float-exact: 19,496 samples (35.8%), 144 studies, 11,450 coordinates.

### Candidate BS2. Between-study soil-pH breadth of guilds

A priori: Bahram et al. 2018 Nature (10.1038/s41586-018-0386-6) reported that fungal diversity responds to soil pH and precipitation, and Větrovský et al. 2019 reported narrower climatic tolerances for mycorrhizal than pathogenic fungi. Neither states a guild difference in soil-pH breadth. Two-sided hypothesis: across studies, the realized SoilGrids pH breadth of ECM, soil-saprotroph and plant-pathogen guilds differs. Breadth is the spread of study-level pH across studies in which a guild is detected after rarefaction, compared among guilds. Node 0003 tested a within-study pH slope of the ECM:saprotroph ratio and was inconclusive; breadth across studies is a different estimand.

Feasibility, natural soils: 43,716 samples, 490 studies, 19,282 coordinates. Coverage: bio1, bio12, bio15, marker, primers, platform and continent 100%; SoilGrids pH 88.5%; reported pH 59.2% (351 studies); sampling year 99.7%; `sample_depth` 91.4%. Marker: ITS2 21,271, ITSboth 14,192, ITS1 8,253. Platform: Illumina 25,570, PacBio 10,043, 454Roche 3,800, DNBSEQ-G400 3,661, IonTorrent 642. Continent: Europe 14,524, Asia 13,636, North America 7,856, Australia 2,771, Africa 2,265, South America 1,675, Antarctica 989. Primer pairs: 60. Samples with any ECM reads 38,206, plant pathogen 42,935, soil saprotroph 43,520.

SoilGrids pH: 461 studies have values. Within-study range median 0.3; 154 studies have range 0. Study-median terciles, cuts 5.4 and 6.1: 157 / 161 / 143. Reported pH within-study range median 1.3, but only 351 studies. SoilGrids is compressed within studies, so breadth must be defined across studies.

Split: discovery 146 studies, 12,710 samples; confirmation 344 studies, 31,006 samples (corrected 2026-12-31; earlier text mistakenly gave the BS3 sample counts). Study-level platform, discovery vs confirmation: Illumina 110/261, 454Roche 19/50, PacBio 9/17, IonTorrent 7/15, DNBSEQ-G400 1/1. Marker studies: ITS2 74/176, ITS1 49/113, ITSboth 23/55. Continent studies: Europe 49/115, Asia 47/109, North America 26/61, South America 9/22, Australia 6/13, Africa 5/12, Antarctica 4/12.

Overlap with 0001–0004: 17,538 samples (40.1%), 132 studies, 10,726 coordinates.

### Candidate BS3. Between-study plant-pathogen read share and precipitation seasonality in natural soils

A priori: Delgado-Baquerizo et al. 2020 linked the soil-borne pathogen proportion to warming, and Li et al. 2023 linked phytopathogen diversity to climate, with a mid-latitude diversity peak. Neither tests precipitation seasonality against pathogen read share. Two-sided hypothesis: across natural-soil studies, the plant-pathogen share of genus-assigned reads differs with study-level bio15. No directional claim is made.

Feasibility is the same natural-soil cohort as BS2: 43,716 samples, 490 studies, 19,282 coordinates, with the same coverage, marker, platform, continent and primer counts. Samples with any plant-pathogen reads: 42,935. Study-level bio15: within-study range median 0.7; 165 studies have range 0, 129 have range >= 10. Terciles of study-median bio15, cuts 30.4 and 61.6: 164 / 163 / 163 studies. Split: discovery 146 studies, 8,836 samples; confirmation 344 studies, 34,880 samples. The seed label differs from BS2, so assignments differ. Study-level platform, discovery vs confirmation: Illumina 104/267, 454Roche 24/45, PacBio 7/19, IonTorrent 10/12, DNBSEQ-G400 1/1. Overlap with 0001–0004: 17,538 samples (40.1%), 132 studies, 10,726 coordinates.

Novelty is narrower than BS1 and BS2 because global pathogen biogeography is already mapped. Ranked last.

### Controls, all three candidates

- Marker, primer pair and platform: feasible. Include marker and platform as fixed effects, and primer pair as a fixed effect or as a study-level stratum. Counts are above.
- Study random effect: feasible. 490 or 592 studies.
- Rarefaction of the primary outcome, reads excluding incertae sedis. Natural soils: 1,000 reads, 41,366 samples and 484 studies (438 with at least 5 samples); 2,000 reads, 36,578 samples and 463 studies (413); 5,000 reads, 27,391 samples and 429 studies (362). Natural plus cropland and anthropogenic: 1,000 reads, 51,658 samples and 584 studies (530); 2,000 reads, 45,344 samples and 563 studies (503); 5,000 reads, 33,921 samples and 525 studies (450). Primary depth 1,000, with 2,000 and 5,000 as sensitivities. Rarefaction must use the per-sample seeded generator.
- Cross-paper duplicate coordinates. Natural soils: 898 of 19,282 exact coordinates are shared by more than one paper, covering 2,467 samples; at 0.01°, 2,824 of 10,471 cells, covering 11,280 samples. Natural plus cropland and anthropogenic: 1,062 of 22,435 exact coordinates, 2,872 samples; at 0.01°, 3,179 of 12,522 cells, 12,609 samples. Resolution rule: assign each shared coordinate, and separately each shared 0.01° cell, to the paper with the most samples there; ties go to the lexicographically smallest paper_ID; drop the other papers' samples at that location from the primary model and restore them in a sensitivity analysis.
- Spatial autocorrelation: feasible. Use 5° spatial blocks as a random effect or block bootstrap, and report residual Moran's I on study centroids.
- Sampling year: `year_of_sampling_from` and `year_of_sampling_to`, coverage 99.7–99.8%. Sampling depth: `sample_depth`, coverage 91.4–92.4%. Both enter as covariates where recorded.

### Ranking

1. BS1, ECM vs AMF read share and bio15. Directional, grounded in Steidinger 2019, 416 confirmation studies. Main risk is ITS detection of AMF.
2. BS2, guild soil-pH breadth. Two-sided, 344 confirmation studies. Main risk is compressed SoilGrids pH and the definition of breadth.
3. BS3, pathogen share and bio15. Two-sided, 344 confirmation studies. Closest to published pathogen biogeography.

Recommendation: BS1.
