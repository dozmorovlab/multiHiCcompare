# Perform fast loess normalization on a Hi-C experiment

Perform fast loess normalization on a Hi-C experiment

## Usage

``` r
fastlo(
  hicexp,
  iterations = 3,
  span = 0.7,
  parallel = FALSE,
  verbose = FALSE,
  max.pool = 0.7
)
```

## Arguments

- hicexp:

  A hicexp object

- iterations:

  The number of iterations (cycles) for fastlo to proceed through.

- span:

  The span of loess fitting. Defaults to 0.7. To automatically calculate
  a span using the GCV set span = NA. However note that setting span =
  NA will significantly slow down the normalization process.

- parallel:

  Logical. Should parallel processing be used?

- verbose:

  Logical, should messages about the normalization be printed?

- max.pool:

  The proportion of unit distances after which all further distances
  will be pooled. Distances before this value will be progressively
  pooled and any distances after this value will be combined into a
  single pool. Defaults to 0.7. Warning: do not adjust this value from
  the default unless you are getting errors related to the lfproc
  function or due to sparsity in fastlo normalization. If these errors
  occur it is due to either sparsity or low variance and max.pool will
  need to be lowered; typically to 0.5 or 0.6.

## Value

A hicexp object that is normalized.

## Details

This function performs the fast loess (fastlo) normalization procedure
on a hicexp object. the fast linear loess ("fastlo") method of Ballman
(2004) that is adapted to Hi-C data on a per-distance basis. To perform
"fastlo" on Hi-C data we first split the data into p pooled matrices.
The "progressive pooling" is used to split up the Hi-C matrix by unit
distance. Fastlo is then performed on the MA plots for each distance
pool. The first pool has the shortest distance, the second pool has the
next two distances, the third pool has the next three, and so on. The
longest distances, defined by `max.pool`, make the last pool. Pools with
fewer than 500 interactions are combined with the previous pool (the
first one, with the next pool). The last pool is not combined, so it may
have fewer than 500 interactions, e.g., in low resolution or sparse
data. See Stansfield et al (2018) for full description.

## Examples

``` r
data("hicexp2")
hicexp2 <- fastlo(hicexp2)
```
