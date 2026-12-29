# Do the ITS1 and ITS2 halves of one full-ITS amplicon recover the same ectomycorrhizal read share? The answer is inconclusive

**Take-home:** In GlobalFungi 6 forest-soil samples where ITS1 and ITS2 come from the same full-ITS amplicon, the pre-specified study-level test found no detectable difference in ectomycorrhizal read share between the two subregions, but this null result is not evidence that they are equivalent.

## What was asked, and why it matters

ITS1 and ITS2 are both widely used fungal barcodes, and earlier comparisons disagreed on how similar their results are (Blaalid et al. 2013, [doi:10.1111/1755-0998.12065](https://doi.org/10.1111/1755-0998.12065); Bazzicalupo et al. 2013, [doi:10.1016/j.funeco.2012.09.003](https://doi.org/10.1016/j.funeco.2012.09.003)). If the subregions gave different ectomycorrhizal (ECM) shares, guild estimates would depend on which one was analysed. This Node compared the ITS1 and ITS2 subregions of the same full-ITS amplicon within the same forest-soil samples in GlobalFungi 6 ([doi:10.1038/s41597-020-0567-7](https://doi.org/10.1038/s41597-020-0567-7)), with ECM genera defined by FungalTraits ([doi:10.1007/s13225-020-00466-2](https://doi.org/10.1007/s13225-020-00466-2)). Both share one primer pair, so studies amplifying ITS1 or ITS2 separately are out of scope.

## What the data showed

The pre-specified test covered 21 ITSboth studies with at least 5 samples (6,435 samples). The typical study contrast, ITS2 minus ITS1, was +0.000012 (95% CI [-0.000019, +0.014128], exact p = 0.3396, q = 0.461; n = 21 studies): 7 contrasts positive, 6 negative, 8 zero. The mean was +0.0174, and individual contrasts ranged from -0.0136 to +0.2825.

A secondary meta-analysis was nominally positive but not after FDR correction (+0.0702 logit units, 95% CI [+0.0191, +0.1213], p = 0.0071, q = 0.078, k = 20 studies).

![ITS1 and ITS2 ectomycorrhizal read shares and their within-study differences across 21 forest-soil studies.](figure.png)

*Figure: (a) ITS1 and ITS2 study medians of ectomycorrhizal read share. (b) Within-study ITS2 minus ITS1 differences and the pooled estimate (95% CI).*

## Main caveats

- No equivalence test was run, so "no detectable difference" does not mean equivalence.
- Read origin is not recorded. Reviewers noted that PacBio long reads can yield both subregions from one molecule, while 454 and Illumina reads are separate, so the pooled null may average two measurement regimes.
- Some robustness checks could never reach p < 0.05; reviewers asked that these be called uninformative rather than null, including the ITS1F/ITS4 stratum (9 studies, p = 0.0625).
- Between-study depth slopes were FDR-significant but fragile to single studies; only the within-study depth slope was null.
- Studies overlap in space: one merged 0.01-degree cluster contains 14 studies.

## What to test next

Do studies amplifying ITS1 or ITS2 separately differ in ECM read share? Does read origin explain why some ITS1F/ITS4 studies shift toward ITS2? Could equivalence bounds separate a true absence of difference from low power?
