# Is soil pH linked to the balance of ectomycorrhizal and saprotrophic fungi within forest-soil studies? The answer is inconclusive

**Take-home:** Within GlobalFungi 6 forest-soil studies, the declared study-level test found no detectable association between study-measured soil pH and the ectomycorrhizal-to-saprotroph read log-ratio, but this null result is not evidence that no association exists.

## What was asked, and why it matters

Global studies have linked soil fungal composition to climate and soil conditions (Tedersoo et al. 2014, [doi:10.1126/science.1256688](https://doi.org/10.1126/science.1256688)). This Node asked a narrower question: within forest-soil studies in GlobalFungi 6 ([doi:10.1038/s41597-020-0567-7](https://doi.org/10.1038/s41597-020-0567-7)), is study-measured pH associated with the balance of ectomycorrhizal (ECM) and saprotrophic fungi, measured as log((ECM reads + 0.5)/(saprotroph reads + 0.5))? Guilds were assigned at genus level with FungalTraits ([doi:10.1007/s13225-020-00466-2](https://doi.org/10.1007/s13225-020-00466-2)). Within-study comparisons avoid mixing protocols and pH methods across studies.

## What the data showed

The cohort holds 10,237 samples from 67 studies, aggregated to 6,175 study-coordinates. Each study's Spearman correlation between pH and the log-ratio was Fisher-z transformed. The typical study correlation, as a Hodges–Lehmann estimate on the Fisher-z scale, was -0.085 (95% CI [-0.171, +0.030], exact p = 0.137, full-family q = 0.212; n = 67 studies). Correlations were negative in 41 studies and positive in 26.

None of the 38 tests had a full-family q below 0.05. A random-effects meta-analysis was also null (pooled -0.036, 95% CI [-0.115, +0.042], p = 0.365), but heterogeneity was large (I2 = 86.15%), and its 95% prediction interval, [-0.581, +0.508], spans negative and positive associations.

![Within-study correlations between soil pH and the ECM:saprotroph log-ratio across 67 forest-soil studies.](figure.png)

*Figure: Study-level pH correlations with the ECM:saprotroph log-ratio, and the pooled estimate.*

## Main caveats

- No equivalence test was run, so the null is not evidence of no association. The data are observational.
- Studies differ widely, so a near-zero average may hide associations of opposite sign in different forest types. Reviewers suggested host trees or soil horizon as possible reasons.
- pH methods differ. The H2O stratum was nominally negative (-0.197, p = 0.0049, n = 34 studies), while the KCl stratum was positive but not significant (+0.185, p = 0.0803, n = 13 studies). Neither survives full-family FDR, and the method signal may be confounded.
- Nearly half of forest soil samples lacked study-measured pH (16,919 of 36,223) and were excluded. Europe accounts for 47.8% of studies.
- Guilds are assigned at genus level, and read shares are compositional, not biomass.

## What to test next

Test whether the pH association differs by pH method, forest type or soil horizon, whether the nominal curvature in within-study pH replicates in studies with wider pH ranges, and whether host-tree data can separate host changes from pH gradients.
