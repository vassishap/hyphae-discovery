# Cropland soils carry a higher share of putative plant-pathogen fungal reads than forest soils, within the same studies

**Take-home:** In 27 GlobalFungi 6 studies that sampled both habitats, cropland soils had a higher putative plant-pathogen share of fungal ITS reads than forest soils, but the association rests largely on *Fusarium* and *Alternaria* and is clearest in studies sequencing both ITS regions.

## What was asked, and why it matters

Higher shares of putative plant pathogens in agricultural soils have been reported before (Idbella & Bonanomi 2023, [doi:10.1016/j.apsoil.2023.105090](https://doi.org/10.1016/j.apsoil.2023.105090); Labouyrie et al. 2023, [doi:10.1038/s41467-023-37937-4](https://doi.org/10.1038/s41467-023-37937-4)). Comparisons across studies, however, can mix land use with primers, ITS region and sequencing platform. This Node asked whether cropland soils have a higher study-median primary plant-pathogen share than forest soils *within* GlobalFungi 6 studies ([doi:10.1038/s41597-020-0567-7](https://doi.org/10.1038/s41597-020-0567-7)) that sampled both. Pathogens were assigned at genus level using FungalTraits ([doi:10.1007/s13225-020-00466-2](https://doi.org/10.1007/s13225-020-00466-2)).

## What the data showed

Across 27 paired studies (7,879 soil samples), cropland medians exceeded forest medians by +0.0490, or +4.90 percentage points (95% CI [0.0187, 0.0842], p = 0.00169, q = 0.00434; 20 of 27 studies positive). A covariate-adjusted mixed model gave +1.025 logit units (95% CI [0.607, 1.444]; n = 7,508 samples), yet the 95% prediction interval for a new study, [-1.000, +3.050], crosses zero.

The difference was clear in ITSboth studies (n = 10, +0.0988, p = 0.00586) but not in ITS2 (n = 10, +0.0369, p = 0.193) or ITS1 (n = 7, +0.0116, p = 0.812) studies. Rarefied pathogen genus richness showed no detected difference (+1.00 genus, 95% CI [-1.00, +3.25], p = 0.287). Without both *Fusarium* and *Alternaria*, the contrast was not significant (+0.0187, 95% CI [-0.0035, 0.0358], p = 0.148).

![Paired forest and cropland study medians of putative plant-pathogen read share, and within-study cropland minus forest differences, for 27 GlobalFungi 6 studies, with the pooled estimate.](figure.png)

*Figure: (A) Forest and cropland study medians of the putative plant-pathogen share of genus-assigned ITS reads for each of the 27 paired studies. (B) Within-study cropland minus forest differences, with the pooled Hodges–Lehmann estimate and its 95% CI.*

## Main caveats

- The data are observational, so this is an association, not a causal effect of cropland.
- The signal depends on two genera whose genus-level labels can include saprotrophs and endophytes.
- Significance is concentrated in ITSboth studies (6,715 of 7,879 samples). Reviewers also asked that the significant weighted marker-heterogeneity test (p = 0.0021) be reported.
- Reviewers flagged shared sites, including 165 exact coordinates shared by the two largest studies. Later checks that dropped shared coordinates (n = 26, p = 0.00117) or merged overlapping studies (n = 24 clusters, p = 0.00434) kept the pooled contrast.
- Cropland libraries were deeper (+2,985 reads, p = 0.0319), though rarefying to 1,000 reads reproduced the contrast.

## What to test next

Does the enrichment hold at species-hypothesis resolution? How does it vary with crop type and management, and why is it largest in ITSboth studies?
