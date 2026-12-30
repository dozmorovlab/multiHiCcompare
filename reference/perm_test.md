# Perform a permutation test to check enrichment of a genomic feature with DIRs detected by multiHiCcompare

Perform a permutation test to check enrichment of a genomic feature with
DIRs detected by multiHiCcompare

## Usage

``` r
perm_test(
  hicexp,
  feature,
  p.adj_cutoff = 10^-10,
  logfc_cutoff = 1,
  num.perm = 1000,
  pval_aggregate = "max"
)
```

## Arguments

- hicexp:

  A Hicexp object which has been compared.

- feature:

  A GRanges object containing locations for a genomic feature you would
  like to test for enrichment in the differentially interacting regions
  (DIRs). Chromosome names can be with or without "chr".

- p.adj_cutoff:

  The adjusted p-value cutoff for declaring a region significant. See
  ?topDirs for more information. Defaults to 10^-10

- logfc_cutoff:

  The log fold change cutoff for a region to be declared significant.
  See ?topDirs for more information. Defaults to 1.

- num.perm:

  The number of permutations to run. Defaults to 1000.

- pval_aggregate:

  Method to aggregate region-specific p-values, see ?topDirs. It does
  not affect the permutation p-value.

## Value

The permutation p-value

## Details

The number of overlaps between the feature and DIRs is compared with the
numbers of overlaps for the same number of regions randomly selected
from all regions tested for differences. The p-value is the proportion
of permutations, including the observed one, with at least as many
overlaps as observed.

## Examples

``` r
data("hicexp_diff")
data("hg19_cyto")
perm_test(hicexp_diff, hg19_cyto, p.adj_cutoff = 0.01, num.perm = 100)
#> There are 0 overlaps between your genomic feature and the significant regions
#> [1] 1
```
