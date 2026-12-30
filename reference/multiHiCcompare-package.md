# multiHiCcompare: normalization and comparison of multiple Hi-C datasets

multiHiCcompare provides functions for the joint normalization and
detection of differential chromatin interactions in Hi-C experiments
with two or more groups and multiple samples per group. The analysis
includes the following steps:

## Details

- [`make_hicexp`](https://dozmorovlab.github.io/multiHiCcompare/reference/make_hicexp.md)
  combines sparse Hi-C matrices into a `Hicexp` object and filters
  interactions.

- [`cyclic_loess`](https://dozmorovlab.github.io/multiHiCcompare/reference/cyclic_loess.md)
  or
  [`fastlo`](https://dozmorovlab.github.io/multiHiCcompare/reference/fastlo.md)
  jointly normalize the data.

- [`hic_exactTest`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_exactTest.md)
  or
  [`hic_glm`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)
  detect differential interactions.

- [`topDirs`](https://dozmorovlab.github.io/multiHiCcompare/reference/topDirs.md),
  [`manhattan_hicexp`](https://dozmorovlab.github.io/multiHiCcompare/reference/manhattan_hicexp.md),
  and other functions summarize, visualize, and export the results.

To learn more, start with the vignettes:
`browseVignettes("multiHiCcompare")`

## See also

Useful links:

- <https://dozmorovlab.github.io/multiHiCcompare/>

- <https://github.com/dozmorovlab/multiHiCcompare>

- Report bugs at <https://github.com/dozmorovlab/multiHiCcompare/issues>

## Author

**Maintainer**: Mikhail Dozmorov <mikhail.dozmorov@gmail.com>
([ORCID](https://orcid.org/0000-0002-0086-8358))

Authors:

- Mikhail Dozmorov <mikhail.dozmorov@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-0086-8358))

- John Stansfield <stansfieldjc@vcu.edu>
