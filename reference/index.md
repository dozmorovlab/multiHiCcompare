# Package index

## Overview

- [`multiHiCcompare`](https://dozmorovlab.github.io/multiHiCcompare/reference/multiHiCcompare-package.md)
  [`multiHiCcompare-package`](https://dozmorovlab.github.io/multiHiCcompare/reference/multiHiCcompare-package.md)
  : multiHiCcompare: normalization and comparison of multiple Hi-C
  datasets

## Creating and accessing Hicexp objects

Combine and filter Hi-C matrices, get data and results.

- [`make_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/make_hicexp.md)
  : Make Hi-C experiment object from data
- [`hic_filter()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_filter.md)
  : Perform filtering on a Hi-C experiment
- [`Hicexp-class`](https://dozmorovlab.github.io/multiHiCcompare/reference/Hicexp-class.md)
  : An S4 class for working with Hi-C data
- [`hic_table()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_table.md)
  : Print the hic_table
- [`results()`](https://dozmorovlab.github.io/multiHiCcompare/reference/results.md)
  : Print the results
- [`meta()`](https://dozmorovlab.github.io/multiHiCcompare/reference/meta.md)
  : Print the metadata
- [`resolution()`](https://dozmorovlab.github.io/multiHiCcompare/reference/resolution.md)
  : Print the resolution
- [`normalized()`](https://dozmorovlab.github.io/multiHiCcompare/reference/normalized.md)
  : Print the indicator for if the data is normalized
- [`show(`*`<Hicexp>`*`)`](https://dozmorovlab.github.io/multiHiCcompare/reference/show.md)
  : Print information about a HiCexp object

## Normalization

Joint normalization of all datasets.

- [`cyclic_loess()`](https://dozmorovlab.github.io/multiHiCcompare/reference/cyclic_loess.md)
  : Cyclic Loess normalization for Hi-C data
- [`fastlo()`](https://dozmorovlab.github.io/multiHiCcompare/reference/fastlo.md)
  : Perform fast loess normalization on a Hi-C experiment
- [`hic_scale()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_scale.md)
  : Perform library scaling on a hicexp object

## Difference detection

- [`hic_exactTest()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_exactTest.md)
  : Perform exact test based difference detection on a Hi-C experiment
- [`hic_glm()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)
  : Function to perform GLM differential analysis on Hi-C experiment

## Differentially interacting regions

Summarize, test for enrichment, and export the results.

- [`topDirs()`](https://dozmorovlab.github.io/multiHiCcompare/reference/topDirs.md)
  : Filter results of multiHiCcompare
- [`perm_test()`](https://dozmorovlab.github.io/multiHiCcompare/reference/perm_test.md)
  : Perform a permutation test to check enrichment of a genomic feature
  with DIRs detected by multiHiCcompare
- [`exportJuicebox()`](https://dozmorovlab.github.io/multiHiCcompare/reference/exportJuicebox.md)
  : Export multiHiCcompare results for visualization in Juicebox

## Visualization

- [`MD_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_hicexp.md)
  : Make MD plots for all combinations of a condition
- [`MD_composite()`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_composite.md)
  : Plot a composite MD plot with the results of a comparison
- [`manhattan_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/manhattan_hicexp.md)
  : Manhattan plot function for results of multiHiCcompare
- [`pval_heatmap()`](https://dozmorovlab.github.io/multiHiCcompare/reference/pval_heatmap.md)
  : Function to visualize p-values from multiHiCcompare results
- [`plot_pvals()`](https://dozmorovlab.github.io/multiHiCcompare/reference/plot_pvals.md)
  : Plot the p-value results from topDirs
- [`plot_counts()`](https://dozmorovlab.github.io/multiHiCcompare/reference/plot_counts.md)
  : Plot the count results from topDirs

## Datasets

- [`HCT116_r1`](https://dozmorovlab.github.io/multiHiCcompare/reference/HCT116_r1.md)
  : A 4 column sparse matrix for a Hi-C matrix.
- [`HCT116_r2`](https://dozmorovlab.github.io/multiHiCcompare/reference/HCT116_r2.md)
  : A 4 column sparse matrix for a Hi-C matrix.
- [`HCT116_r3`](https://dozmorovlab.github.io/multiHiCcompare/reference/HCT116_r3.md)
  : A 4 column sparse matrix for a Hi-C matrix.
- [`HCT116_r4`](https://dozmorovlab.github.io/multiHiCcompare/reference/HCT116_r4.md)
  : A 4 column sparse matrix for a Hi-C matrix.
- [`HCT116_r5`](https://dozmorovlab.github.io/multiHiCcompare/reference/HCT116_r5.md)
  : A 4 column sparse matrix for a Hi-C matrix.
- [`HCT116_r6`](https://dozmorovlab.github.io/multiHiCcompare/reference/HCT116_r6.md)
  : A 4 column sparse matrix for a Hi-C matrix.
- [`hicexp2`](https://dozmorovlab.github.io/multiHiCcompare/reference/hicexp2.md)
  : hicexp object with 4 samples from two groups.
- [`hicexp_diff`](https://dozmorovlab.github.io/multiHiCcompare/reference/hicexp_diff.md)
  : hicexp object with 4 samples from two groups.
- [`hg19_cyto`](https://dozmorovlab.github.io/multiHiCcompare/reference/hg19_cyto.md)
  : A GenomicRanges object containing centromeric, gvar, and stalk
  regions.
- [`hg38_cyto`](https://dozmorovlab.github.io/multiHiCcompare/reference/hg38_cyto.md)
  : A GenomicRanges object containing centromeric, gvar, and stalk
  regions.
