# Print the hic_table

Print the hic_table

## Usage

``` r
hic_table(x)

# S4 method for class 'Hicexp'
hic_table(x)
```

## Arguments

- x:

  The Hicexp object

## Value

Hicexp class information

## Examples

``` r
data('hicexp2')
hic_table(hicexp2)
#>          chr  region1  region2     D   IF1   IF2   IF3   IF4
#>        <num>    <int>    <int> <num> <num> <num> <num> <num>
#>     1:    22 16000000 16000000     0    11    10     3     9
#>     2:    22 16300000 16300000     0    15    13    15    11
#>     3:    22 16500000 16500000     0     4     6     5    13
#>     4:    22 16800000 16800000     0   379   498   257   332
#>     5:    22 16800000 16900000     1    70   107    34    32
#>    ---                                                      
#> 43266:    22 51000000 51100000     1  1862  2460   629   803
#> 43267:    22 51000000 51200000     2    35    49    11    10
#> 43268:    22 51100000 51100000     0  4249  5805  1742  2221
#> 43269:    22 51100000 51200000     1    91    89    28    21
#> 43270:    22 51200000 51200000     0    20    36    17    11
```
