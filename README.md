# multiHiCcompare

<!-- badges: start -->
[![R-CMD-check](https://github.com/dozmorovlab/multiHiCcompare/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/dozmorovlab/multiHiCcompare/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/dozmorovlab/multiHiCcompare/actions/workflows/pkgdown.yaml/badge.svg)](https://dozmorovlab.github.io/multiHiCcompare/)
[![Bioconductor release](https://bioconductor.org/shields/build/release/bioc/multiHiCcompare.svg)](https://bioconductor.org/checkResults/release/bioc-LATEST/multiHiCcompare)
[![Bioconductor devel](https://bioconductor.org/shields/build/devel/bioc/multiHiCcompare.svg)](https://bioconductor.org/checkResults/devel/bioc-LATEST/multiHiCcompare)
<!-- badges: end -->

## Overview

`multiHiCcompare` is an R/Bioconductor package for the joint normalization and comparison of multiple Hi-C datasets, with two or more groups and multiple samples per group. It is an extension of [HiCcompare](https://bioconductor.org/packages/HiCcompare/), which compares two Hi-C datasets.

`multiHiCcompare` operates on processed Hi-C data, i.e., chromatin interaction matrices in the sparse upper triangular or BEDPE formats. There are many sources of public Hi-C data, such as the [Aiden Lab](http://aidenlab.org/data.html) (`.hic` files) and the [4DN data portal](https://data.4dnucleome.org/) (`.cool` files). The main functions are:

- `make_hicexp()` - combines Hi-C matrices into a `Hicexp` object and filters interactions
- `cyclic_loess()` and `fastlo()` - jointly normalize the data to remove biases between datasets
- `hic_exactTest()` and `hic_glm()` - detect differential interactions between groups at each distance using the `edgeR` package. `hic_glm()` can account for batches and other covariates
- `topDirs()`, `manhattan_hicexp()`, `perm_test()`, `exportJuicebox()` - summarize, visualize, test for enrichment, and export differentially interacting regions

See the [Get started](https://dozmorovlab.github.io/multiHiCcompare/articles/multiHiCcompare.html) vignette for the full workflow, and the [Changelog](https://dozmorovlab.github.io/multiHiCcompare/news/index.html) for the latest changes.

## Installation

Install the release version from [Bioconductor](https://bioconductor.org/packages/multiHiCcompare/):

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("multiHiCcompare")
```

Or, install the development version from GitHub:

```r
BiocManager::install("dozmorovlab/multiHiCcompare")
```

To convert `.cool`, HiC-Pro, and full Hi-C matrices, also install `HiCcompare`:

```r
BiocManager::install("HiCcompare")
```

## Usage

Hi-C data should have four columns, the chromosome, the start of the first interacting region, the start of the second interacting region, and the interaction frequency (IF):

```
  chr  region1  region2 IF
1  22 16000000 16000000 11
2  22 16100000 16100000  1
3  22 16200000 16200000  3
...
```

The example below compares two groups of HCT-116 cell line samples, three samples per group, chromosome 22 at 100kb resolution. These data are included in the package.

```r
library(multiHiCcompare)
data("HCT116_r1", "HCT116_r2", "HCT116_r3", "HCT116_r4", "HCT116_r5", "HCT116_r6")

# Create the `Hicexp` object
hicexp <- make_hicexp(HCT116_r1, HCT116_r2, HCT116_r3, 
                      HCT116_r4, HCT116_r5, HCT116_r6, 
                      groups = c(1, 1, 1, 2, 2, 2))

# Jointly normalize the data
hicexp <- fastlo(hicexp)

# Detect differential interactions
hicexp <- hic_exactTest(hicexp)

# View the top differentially interacting regions
topDirs(hicexp)
manhattan_hicexp(hicexp, pval_aggregate = "count")
```

For more examples, see `browseVignettes("multiHiCcompare")`, our [tutorial](https://doi.org/10.1002/cpbi.76) on the detection of differentially interacting chromatin regions in Current Protocols in Bioinformatics, and the [HiCcompareWorkshop](https://github.com/mdozmorov/HiCcompareWorkshop) presented at the Bioconductor 2020 conference.

## Citation

Please cite `multiHiCcompare` if you use it in your analysis:

Stansfield, John C., Kellen G. Cresswell, and Mikhail G. Dozmorov. "[multiHiCcompare: Joint Normalization and Comparative Analysis of Complex Hi-C Experiments](https://doi.org/10.1093/bioinformatics/btz048)." Bioinformatics 35, no. 17 (September 2019): 2916-2923.

## Contributions & Support

Suggestions for new features and bug reports are welcome. Please create a new [issue](https://github.com/dozmorovlab/multiHiCcompare/issues).

Authors: [@jstansfield0](https://github.com/jstansfield0) and [@mdozmorov](https://github.com/mdozmorov) (maintainer).
