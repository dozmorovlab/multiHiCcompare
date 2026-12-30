# Changelog

## multiHiCcompare 1.33.1 (2026-12-30)

- Correct p-values in
  [`perm_test()`](https://dozmorovlab.github.io/multiHiCcompare/reference/perm_test.md),
  which ignored permutations with as many overlaps as observed; repeat
  analyses that used it. The likelihood ratio test in
  [`hic_glm()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)
  uses a dispersion of each interaction, as intended in `edgeR`, which
  reduces false positives in highly variable data. The default `QLFTest`
  is still recommended.
- [`topDirs()`](https://dozmorovlab.github.io/multiHiCcompare/reference/topDirs.md)
  and
  [`manhattan_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/manhattan_hicexp.md)
  count an interaction of a region with itself once, include p-values
  equal to the cutoff, and correctly combine very small p-values, so
  results for some regions change.
  [`topDirs()`](https://dozmorovlab.github.io/multiHiCcompare/reference/topDirs.md)
  returns p-values as numbers.
- [`make_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/make_hicexp.md)
  checks resolutions, duplicated and inter-chromosomal interactions, and
  reports removed regions and unsupported chromosome names
  ([\#19](https://github.com/dozmorovlab/multiHiCcompare/issues/19),
  [\#22](https://github.com/dozmorovlab/multiHiCcompare/issues/22)).
  Support several coefficients or contrasts
  ([\#8](https://github.com/dozmorovlab/multiHiCcompare/issues/8)), and
  fix handling of chromosomes in
  [`pval_heatmap()`](https://dozmorovlab.github.io/multiHiCcompare/reference/pval_heatmap.md),
  [`perm_test()`](https://dozmorovlab.github.io/multiHiCcompare/reference/perm_test.md),
  [`exportJuicebox()`](https://dozmorovlab.github.io/multiHiCcompare/reference/exportJuicebox.md),
  [`hic_filter()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_filter.md),
  and
  [`hic_scale()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_scale.md).
- Remove `metap`, `GenomeInfoDb`, and `GenomeInfoDbData` dependencies,
  suggest `HiCcompare`, include annotations for the Juicebox vignette,
  update documentation
  ([\#23](https://github.com/dozmorovlab/multiHiCcompare/issues/23)) and
  website.

## multiHiCcompare 1.31.1 (2026-07-09)

- Remove `aggregation` package dependency
- Add metap implementation of fisher p-value aggregation
- Add custom implementation of Sidak p-value aggregation
- Remove support for Lancaster p-value aggregation

## multiHiCcompare 1.13.0 (2022-04-21)

- Match NEWS and DESCRIPTION versioning

## multiHiCcompare 1.12.0 (2020-11-23)

- Update selection of significant results in the ‘topDirs’ function.
  Major change, results will be more strict compared to pre-2.0.0
  version
- Removed ‘BLMA’ and ‘metap’ dependency, added ‘aggregation’ dependency
- P-values are aggregated using ‘max’ by default. I.e., for a region
  differentially interacting with multiple regions, a maximum p-value
  will be selected. Fisher, Lancaster, and Sidak methods are also
  available
- Harmonize counting of significant regions using ‘p.adj_cutoff’ only
  (‘alpha’ cutoff removed)
- The ‘manhattan’ function is harmonized with ‘topDirs’
- The ‘perm_test’ function is harmonized with ‘topDirs’
- Update vignettes to match functions

## multiHiCcompare 1.7.1 (2020-08-28)

- Track NEWS
- Bump version
- Update R version dependency from 3.5.0 to 4.0
- Add exported objects to NAMESPACE that caused BiocCheck error
- Add CITATION, also to README.md file
- Update DESCRIPTION
  - Add Mikhail Dozmorov as Maintainer
  - Add URL and BugReports fields
