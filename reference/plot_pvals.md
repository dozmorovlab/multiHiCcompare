# Plot the p-value results from topDirs

Plot the p-value results from topDirs

## Usage

``` r
plot_pvals(dirs, plot.chr = NA)
```

## Arguments

- dirs:

  The output of the topDirs function when the return_df option is set to
  "bed".

- plot.chr:

  A numeric value indicating a specific chromosome number to subset the
  plot to. Defaults to NA indicating that all chromosomes will be
  plotted.

## Value

A plot.

## Examples

``` r
data('hicexp_diff')
dirs <- topDirs(hicexp_diff, return_df = 'bed')
plot_pvals(dirs)
```
