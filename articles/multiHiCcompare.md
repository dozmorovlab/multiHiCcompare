# multiHiCcompare Vignette

## Introduction

`multiHiCcompare` is an extension of the original `HiCcompare` package.
It provides functions for the joint normalization and detection of
differential chromatin interactions between multiple Hi-C datasets.
`multiHiCcompare` operates on processed Hi-C data in the form of
chromosome-specific chromatin interaction matrices. It accepts
four-column tab-separated text files storing chromatin interaction
matrices in a sparse matrix format (see [Creating the hicexp
object](#hicexp)). Functions to convert popular Hi-C data formats
(`.hic`, `.cool`) to sparse format are available (see
[`?HiCcompare::cooler2sparse`](https://rdrr.io/pkg/HiCcompare/man/cooler2sparse.html),
and the examples below). `multiHiCcompare` differs from other packages
that attempt to compare Hi-C data in that it works on processed data in
chromatin interaction matrix format instead of raw sequencing data. In
addition, `multiHiCcompare` provides a non-parametric method for the
joint normalization and removal of biases between multiple Hi-C datasets
for comparative analysis. `multiHiCcompare` also provides a general
linear model (GLM) based framework for detecting differences in Hi-C
data.

## How to use `multiHiCcompare`

### Install `multiHiCcompare` from Bioconductor

\
`BiocManager``::`[`install`](https://bioconductor.github.io/BiocManager/reference/install.html)`(``"multiHiCcompare"``)`\
[`library`](https://rdrr.io/r/base/library.html)`(`[`multiHiCcompare`](https://dozmorovlab.github.io/multiHiCcompare/)`)`

Functions to convert Hi-C data to the sparse format (`cooler2bedpe`,
`cooler2sparse`, `hicpro2bedpe`, `full2sparse`) are in the
[HiCcompare](https://bioconductor.org/packages/HiCcompare/) package. If
you need them, install it with `BiocManager::install("HiCcompare")`.

### Getting Hi-C Data

You will need processed Hi-C data in the form of sparse upper triangular
matrices or BEDPE files to use `multiHiCcompare`. Data is available from
several sources and two examples for downloading and extracting data are
listed below. If you have full Hi-C contact matrices, you can convert
them to sparse upper triangular format using the
[`HiCcompare::full2sparse`](https://rdrr.io/pkg/HiCcompare/man/full2sparse.html)
function, see [Creating the hicexp object](#hicexp).

#### Extracting data from `.hic` files

Hi-C data is available from several sources and in many formats.
`multiHiCcompare` is built to work with the sparse upper triangular
matrix format popularized by the lab of Erez Lieberman-Aiden
[http://aidenlab.org/data.html](http://aidenlab.org/data.md). If you
already have Hi-C data either in the form of a sparse upper triangular
matrix or a full contact matrix you can skip to the creating the
`hicexp` object section. If you obtain data from the Aiden Lab in the
`.hic` format you will need to first extract the matrices that you wish
to compare.

1.  Download the `straw` software from
    <https://github.com/aidenlab/straw/wiki> and install it.
    Alternatively, the
    [strawr](https://CRAN.R-project.org/package=strawr) R package reads
    `.hic` files directly into R.
2.  Use `straw` to extract a Hi-C sparse upper triangular matrix. An
    example is below:

Say we downloaded and uncompressed the `GSE63525_K562_combined_30.hic`
file from GEO
<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525>.

To extract the raw matrix corresponding to chromosome 22 at the 500kb
resolution we would use the following command within the terminal

`./straw NONE GSE63525_K562_combined_30.hic 22 22 BP 500000 > K562.chr22.500kb.txt`

This will extract the matrix from the `.hic` file and save it to the
`K562.chr22.500kb.txt` text file, in the sparse upper triangular matrix
format. See more examples on how to use `straw` at
<https://github.com/aidenlab/straw/wiki/CPP#running>. Straw requires
several inputs for the extraction of data from a `.hic` file.

`<NONE/VC/VC_SQRT/KR> <hicFile(s)> <chr1>[:x1:x2] <chr2>[:y1:y2] <BP/FRAG> <binsize>`

The first argument is the normalization method. For use in
`multiHiCcompare` you want the raw data so you should select `NONE`. The
second argument is the `.hic` file name. Next is the chromosome numbers
of the matrix you want. For an intrachromosomal contact map, both should
be the same as in the above example. If you want a matrix of
interchromosomal interactions, you can use different chromosomes,
i.e. interactions between chromosome 1 and chromosome 2 (note that
`multiHiCcompare` uses only intrachromosomal interactions). The next
argument is whether you want basepair or fragment files. For
`multiHiCcompare` use `BP`. The final argument is the bin size of the
matrix (the resolution). To extract a matrix at a resolution of 1MB
enter `1000000`. Typical bin sizes are 1MB, 500KB, 100KB, 50KB, 5KB,
1KB. Note that most matrices with resolutions higher than 100KB (i.e.,
matrices with resolutions of 1KB - 50KB) are typically too sparse (due
to insufficient sequencing coverage) for analysis in `multiHiCcompare`.

From here we can import the matrix into R as you would normally for any
tab-delimited file.

3.  Import the data into R
    `K562.chr22 <- read.table('K562.chr22.500kb.txt', header=FALSE)`
4.  Repeat these steps for any other Hi-C dataset that you wish to
    compare to the first dataset using `multiHiCcompare`.

#### Extracting data from `.cool` files

Hi-C data in the `.cool` format, used by the
[cooler](https://cooler.readthedocs.io/en/latest/) software, are
available from [GEO](https://www.ncbi.nlm.nih.gov/geo/) and the [4DN
data portal](https://data.4dnucleome.org/). To use them in
`multiHiCcompare`, follow these steps:

1.  Download and install `cooler` from
    <https://cooler.readthedocs.io/en/latest/>
2.  Download a `.cool` file, e.g., `GSM5981806_HiC_UT242.cool` from GEO
    [GSE199695](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199695).
3.  See `cooler dump --help` for data extraction options. To extract the
    contact matrix we use the following command in the terminal:\
    `cooler dump --join GSM5981806_HiC_UT242.cool > GSM5981806_HiC_UT242.txt`
4.  Read in the text file as you would any tab-delimited file in R\
    `UT242 <- read.table("GSM5981806_HiC_UT242.txt", header = FALSE)`
5.  Repeat the steps for the other Hi-C datasets. These data are in the
    7 column BEDPE format and can be entered into
    [`make_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/make_hicexp.md)
    without conversion.

Alternatively, single-resolution `.cool` files can be read directly into
R.

\
`dat`` ``<-`` ``HiCcompare``::`[`cooler2bedpe`](https://rdrr.io/pkg/HiCcompare/man/cooler2bedpe.html)`(``path ``=`` ``"GSM5981806_HiC_UT242.cool"``)`\
`# combine intrachromosomal matrices into one table`\
`UT242`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, ``dat``$``cis``)`

#### Using data from HiC-Pro

HiC-Pro is another tool for processing raw Hi-C data into usable matrix
files. HiC-Pro will produce a `.matrix` file and a `.bed` file for the
data. These `.matrix` files are in a sparse upper triangular format
similar to the results of Juicer and the dumped contents of a `.hic`
file, however instead of using the genomic start coordinates for the
first two columns of the sparse matrix they use an ID number. The `.bed`
file contains the mappings for each of these IDs to their genomic
coordinates. The original `HiCcompare` package includes a function to
convert the results of HiC-Pro into a usable format for analysis in
`multiHiCcompare`. When using data from HiC-Pro, it is important to use
the raw `.matrix` files and NOT the iced `.matrix` files. The iced
`.matrix` files have already had ICE normalization applied to them and
are not suitable for entry into `multiHiCcompare`. Here we convert
HiC-Pro data for input into `multiHiCcompare`:

\
`# read in files`\
`mat`` ``<-`` `[`read.table`](https://rdrr.io/r/utils/read.table.html)`(``"hic_1000000.matrix"``)`\
`bed`` ``<-`` `[`read.table`](https://rdrr.io/r/utils/read.table.html)`(``"hic_1000000_abs.bed"``)`\
`# convert to BEDPE`\
`dat`` ``<-`` ``HiCcompare``::`[`hicpro2bedpe`](https://rdrr.io/pkg/HiCcompare/man/hicpro2bedpe.html)`(``mat``, ``bed``)`\
`# NOTE: hicpro2bedpe returns a list of lists. `\
`#   The first list, dat$cis, contains the intrachromosomal contact matrices`\
`# NOTE: dat$trans contains the interchromosomal `\
`#   contact matrix which is not used in multiHiCcompare.`\
`# combine intrachromosomal matrices into one table`\
`sample1`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, ``dat``$``cis``)`

See the help using
[`?HiCcompare::hicpro2bedpe`](https://rdrr.io/pkg/HiCcompare/man/hicpro2bedpe.html)
for more details.

### Parallel Processing

Hi-C data is large, especially at high resolutions, and loess
normalization is computationally intensive. `multiHiCcompare` was built
with parallelization in mind and the best performance when working with
large Hi-C experiments (many samples or high resolution) will be
achieved when using a computing cluster. Parallel processing can be used
for all normalization and comparison functions by setting
`parallel = TRUE` in the function options. `multiHiCcompare` uses the
Bioconductor `BiocParallel` package for parallel processing. You can set
the number of processors to use on Linux with the following command:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`BiocParallel`](https://github.com/Bioconductor/BiocParallel)`)`\
`numCores`` ``<-`` ``20`\
[`register`](https://rdrr.io/pkg/BiocParallel/man/register.html)`(`[`MulticoreParam`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)`(``workers ``=`` ``numCores``)``, default ``=`` ``TRUE``)`

Or on Windows with:

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`BiocParallel`](https://github.com/Bioconductor/BiocParallel)`)`\
`numCores`` ``<-`` ``20`\
[`register`](https://rdrr.io/pkg/BiocParallel/man/register.html)`(`[`SnowParam`](https://rdrr.io/pkg/BiocParallel/man/SnowParam-class.html)`(``workers ``=`` ``numCores``)``, default ``=`` ``TRUE``)`

where `numCores` is the user-set number of processing cores to be used.
For parallel processing in `multiHiCcompare`, jobs are split by
chromosome and sometimes distance thus the more processors used, the
quicker the function will run. For maximum speed, it is recommended to
set `numCores` to the maximum number of processors available.

### Creating the `hicexp` object

#### Sparse upper triangular format

A sparse matrix format represents a relatively compact and
human-readable way to store pair-wise interactions. It is a
tab-delimited text format containing three columns: “region1” - a start
coordinate (in bp) of the first region, “region2” a start coordinate of
the second region, and “IF” - the interaction frequency between them
(IFs). Zero IFs are dropped (hence, the *sparse* format). Since the full
matrix of chromatin interactions is symmetric, only the upper triangular
portion, including the diagonal, is stored. Typically matrices in this
format are stored in separate text files for each chromosome. For use in
`multiHiCcompare`, you will need to add a column for the chromosome
before them. Chromosome names should be numbers, X, or Y, with or
without “chr”. They are stored as numbers, X and Y become 23 and 24. If
you are planning to analyze data for more than a single chromosome, you
will need to concatenate these matrices together. A sparse Hi-C matrix
ready to be input into `multiHiCcompare` should look like the following:

\
[`data`](https://rdrr.io/r/utils/data.html)`(``"HCT116_r1"``)`` ``# load example sparse matrix`\
[`head`](https://rdrr.io/r/utils/head.html)`(``HCT116_r1``)`\
`#>   "22"       V1       V2 V3`\
`#> 1   22 16000000 16000000 11`\
`#> 2   22 16100000 16100000  1`\
`#> 3   22 16200000 16200000  3`\
`#> 4   22 16300000 16300000 15`\
`#> 5   22 16400000 16400000  3`\
`#> 6   22 16400000 16500000  1`\
[`colnames`](https://rdrr.io/r/base/colnames.html)`(``HCT116_r1``)`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``'chr'``, ``'region1'``, ``'region2'``, ``'IF'``)`` ``# rename columns`\
[`head`](https://rdrr.io/r/utils/head.html)`(``HCT116_r1``)`` ``# matrix ready to be input into multiHiCcompare`\
`#>   chr  region1  region2 IF`\
`#> 1  22 16000000 16000000 11`\
`#> 2  22 16100000 16100000  1`\
`#> 3  22 16200000 16200000  3`\
`#> 4  22 16300000 16300000 15`\
`#> 5  22 16400000 16400000  3`\
`#> 6  22 16400000 16500000  1`

If you have full Hi-C contact matrices you can convert them to sparse
upper triangular matrices using the
[`HiCcompare::full2sparse`](https://rdrr.io/pkg/HiCcompare/man/full2sparse.html)
function and then add a column indicating the chromosome.

Say we have data from 2 experimental conditions with 2 samples each. We
can make a `hicexp` object by doing the following.

\
[`data`](https://rdrr.io/r/utils/data.html)`(``"HCT116_r1"``, ``"HCT116_r2"``, ``"HCT116_r4"``, ``"HCT116_r5"``)`\
`hicexp1`` ``<-`` `[`make_hicexp`](https://dozmorovlab.github.io/multiHiCcompare/reference/make_hicexp.md)`(``HCT116_r1``, ``HCT116_r2``, ``HCT116_r4``, ``HCT116_r5``, `\
`                       groups ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``, ``1``, ``1``)``, `\
`                       zero.p ``=`` ``0.8``, A.min ``=`` ``5``, filter ``=`` ``TRUE``,`\
`                       remove.regions ``=`` ``hg19_cyto``)`\
`#> Removed 1729 of 43270 interactions overlapping remove.regions`\
`#> Default remove.regions are hg19 centromeric, gvar, and stalk regions, change them if your data are not on hg19`\
`hicexp1`\
`#> Hi-C Experiment Object `\
`#> 2 experimental groups `\
`#> Group 1 has 2 samples `\
`#> Group 2 has 2 samples`

The `groups` option specifies the experimental groups. You must enter a
vector the length of the number of Hi-C matrices with indicators for
which group each matrix belongs to. An optional covariate `data.frame`
with rows corresponding to the Hi-C matrices and columns for each
additional covariate can be provided with the `covariates` option.

The first group is the reference, i.e., positive log fold changes
indicate higher interaction frequencies in the second group. Groups are
ordered alphabetically, which may not be what you need, e.g., “treated”
precedes “untreated”. Use a factor to define the order,
`groups = factor(c("untreated", "untreated", "treated", "treated"), levels = c("untreated", "treated"))`.

Filtering can be performed when creating a `hicexp` object using the
`zero.p` and `A.min` options in the `make_hicexp` function. The `zero.p`
option allows for filtering by the proportion of zero IFs for an
interaction. The `A.min` allows for filtering by a minimum average IF
value. These options can be used together or individually to filter your
data. Filtering is important to remove interactions with lots of 0 IFs
and low average expression. These interactions tend to not be very
interesting and can easily become a false positive during difference
detection. Additionally, removing these interactions will increase the
computational speed of `multiHiCcompare`. If for some reason you do not
want to filter the data simply set `filter = FALSE`.

Additionally, you can filter out specific genomic regions such as
centromeres or blacklisted regions. `multiHiCcompare` comes with
built-in regions to be filtered for hg19 and hg38 which can be accessed
like so.

\
[`data`](https://rdrr.io/r/utils/data.html)`(``"hg19_cyto"``)`\
[`data`](https://rdrr.io/r/utils/data.html)`(``"hg38_cyto"``)`\
\
`hg19_cyto`\
`#> GRanges object with 70 ranges and 2 metadata columns:`\
`#>        seqnames              ranges strand |      arm  feature`\
`#>           <Rle>           <IRanges>  <Rle> | <factor> <factor>`\
`#>    [1]        1 121500000-125000000      * |    p11.1     acen`\
`#>    [2]        1 125000000-128900000      * |    q11       acen`\
`#>    [3]        1 128900000-142600000      * |    q12       gvar`\
`#>    [4]       10   38000000-40200000      * |    p11.1     acen`\
`#>    [5]       10   40200000-42300000      * |    q11.1     acen`\
`#>    ...      ...                 ...    ... .      ...      ...`\
`#>   [66]       23   58100000-60600000      * |    p11.1     acen`\
`#>   [67]       23   60600000-63000000      * |    q11.1     acen`\
`#>   [68]       24   11600000-12500000      * |    p11.1     acen`\
`#>   [69]       24   12500000-13400000      * |    q11.1     acen`\
`#>   [70]       24   28800000-59373566      * |    q12       gvar`\
`#>   -------`\
`#>   seqinfo: 24 sequences from an unspecified genome; no seqlengths`

By default, the `make_hicexp` function will remove the `hg19_cyto`
regions and print the number of removed interactions. If your data was
not aligned to hg19 or you want other regions to be removed, you can
create a `GenomicRanges` object containing the ranges to be removed and
set the `remove.regions` option to this object. Set
`remove.regions = NULL` to keep all regions.

#### The `hicexp` object

The `hicexp` S4 class has several slots which can be accessed with the
accessor functions
[`hic_table()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_table.md),
[`results()`](https://dozmorovlab.github.io/multiHiCcompare/reference/results.md),
and
[`meta()`](https://dozmorovlab.github.io/multiHiCcompare/reference/meta.md).
The `hic_table` slot contains the Hi-C matrix in sparse format. The
first four columns are the chromosome, region1 start location, region2
start location, and unit distance. All following columns contain the IFs
for that interacting pair from each sample. The `comparison` slot is
empty at creation but will be filled following use of one of the
comparison functions. It contains the same first four columns as the
`hic_table` slot, but also has the logFC - log fold change between
conditions, logCPM - log counts per million, p.value, and p.adj -
multiple testing corrected p-value columns which indicate the
significance of the difference for each interacting pair of regions
between the conditions. Access the `comparison` slot using
[`results()`](https://dozmorovlab.github.io/multiHiCcompare/reference/results.md).
The `metadata` slot contains the `data.frame` of covariates for the
experiment. Access the `metadata` slot by using
[`meta()`](https://dozmorovlab.github.io/multiHiCcompare/reference/meta.md).
The other slots are mainly for internal use, and the typical user does
not need to be concerned with them.

### Normalization

`multiHiCcompare` comes with a few methods for normalizing your Hi-C
data. Our joint normalization methods are again based on the MD plot as
in the original `HiCcompare`. The MD plot is similar to the MA plot or
the Bland-Altman plot. $`M`$ is the $`log2`$ difference between the
interaction frequencies from the two datasets. $`D`$ is the unit
distance between the two interacting regions. Loess is performed on the
data after it is represented in the MD coordinate system.

#### Library scaling

The simplest form of normalization to compare Hi-C data is library
scaling. `multiHiCcompare` provides the
[`hic_scale()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_scale.md)
function to scale the Hi-C libraries from each sample to the size of the
smallest library. If you believe that any trends present in your data
are important differences and not due to bias, then you can use library
scaling for normalizing your data as follows.

\
[`data`](https://rdrr.io/r/utils/data.html)`(``"hicexp2"``)`\
`hicexp2`` ``<-`` `[`hic_scale`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_scale.md)`(``hicexp2``)`

Note that you need to use either simple scaling or loess normalization
method. It is recommended to use either cyclic loess or fast loess that
will implicitly rescale the libraries and remove unwanted trends.

#### Cyclic Loess Normalization

`multiHiCcompare` provides a cyclic loess method for the joint
normalization of multiple Hi-C datasets. The method is based on
representing the data on an MD plot. The MD plot is similar to the MA
plot (Bland-Altman plot) which is commonly used for the visualization of
gene expression differences. $`M`$ is defined as the log difference
between the two data sets $`M = log_2(IF_2/IF_1)`$, where $`IF_1`$ and
$`IF_2`$ are interaction frequencies of the first and the second Hi-C
datasets, respectively. $`D`$ is defined as the distance between two
interacting regions, expressed in unit-length of the $`X`$ resolution of
the Hi-C data. A loess regression curve is fit through the MD plot and
used to remove global biases by centering the $`M`$ differences around
$`M=0`$ baseline.

The cyclic loess algorithm proceeds through the following steps.

1.  Choose two out of the $`N`$ total samples then generate an MD plot.
2.  Fit a loess curve $`f(d)`$ to the MD plot.
3.  Subtract $`f(d)/2`$ from the first dataset and add $`f(d)/2`$ to the
    second.
4.  Repeat until all unique pairs have been compared.
5.  Repeat until convergence.

To perform cyclic loess on your Hi-C data you will need to use the
[`cyclic_loess()`](https://dozmorovlab.github.io/multiHiCcompare/reference/cyclic_loess.md)
function as shown below:

\
`hicexp1`` ``<-`` `[`cyclic_loess`](https://dozmorovlab.github.io/multiHiCcompare/reference/cyclic_loess.md)`(``hicexp1``, verbose ``=`` ``FALSE``, `\
`                        parallel ``=`` ``FALSE``, span ``=`` ``0.2``)`\
`# make MD plot`\
[`MD_hicexp`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_hicexp.md)`(``hicexp1``)`

![MD plots of all pairs of samples after cyclic loess
normalization](multiHiCcompare_files/figure-html/unnamed-chunk-11-1.png)

As can be seen in the above MD plots, the data for each sample has been
jointly normalized with all other samples. Note that the user can set
the span option. A user-set span will run quicker than the default
option of automatically calculating the span. It is best to use the
automatic span calculation if you have not worked with the data before,
but if you are familiar with it then setting the span is a way to speed
up processing. The `hic_table` slot in the `hicexp` object has also been
updated with the normalized IFs.

\
[`hic_table`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_table.md)`(``hicexp1``)`\
`#>          chr  region1  region2     D        IF1        IF2        IF3`\
`#>        <num>    <int>    <int> <num>      <num>      <num>      <num>`\
`#>     1:    22 18000000 18000000     0 3994.54950 4207.14298 3583.35816`\
`#>     2:    22 18000000 18100000     1 1087.38468  936.43876  744.74297`\
`#>     3:    22 18000000 18200000     2  600.69152  614.36627  623.99619`\
`#>     4:    22 18000000 18300000     3  297.48770  345.41764  326.72390`\
`#>     5:    22 18000000 18400000     4  252.32000  232.99409  266.59312`\
`#>    ---                                                               `\
`#> 41537:    22 51000000 51100000     1 1348.97381 1462.85583 1059.53740`\
`#> 41538:    22 51000000 51200000     2   25.44798   29.19462   18.89378`\
`#> 41539:    22 51100000 51100000     0 3032.96201 3396.17438 2982.54168`\
`#> 41540:    22 51100000 51200000     1   65.66537   52.53394   47.81839`\
`#> 41541:    22 51200000 51200000     0   13.99134   20.64923   29.81110`\
`#>               IF4`\
`#>             <num>`\
`#>     1: 3757.12245`\
`#>     2:  875.54153`\
`#>     3:  608.10547`\
`#>     4:  323.20642`\
`#>     5:  225.53717`\
`#>    ---           `\
`#> 41537: 1107.08080`\
`#> 41538:   13.95571`\
`#> 41539: 3106.75887`\
`#> 41540:   29.32062`\
`#> 41541:   15.78358`

The runtime of cyclic loess can be decreased when multiple processors
are available by setting the `parallel` option to `TRUE`. This option
splits up the data by chromosome and sends each chromosome’s data to a
parallel processor.

#### Fast Loess Normalization (Fastlo)

In addition to the standard cyclic loess method, `multiHiCcompare` also
implements the Fast Loess (Fastlo) joint normalization algorithm. Our
implementation of fastlo is adapted to Hi-C data on a per-distance
basis. To perform “fastlo” on Hi-C data we first split the data into
$`p`$ pooled matrices. The “progressive pooling” is used to split up the
Hi-C matrix by unit distance such that distance 0 is its own pool,
distances 1 and 2 are pooled, distance 3, 4, 5 are pooled, and so on
until all unit distances belong to one of $`p`$ pools. The longest
distances (at least 30% by default, see the `max.pool` option) make the
last pool. Pools with fewer than 500 interactions are combined with the
previous pool, except the last one, which may be smaller, e.g., in low
resolution data. Each matrix will have an $`IF_{gj}`$ value with $`g`$
interacting pairs for each of the $`j`$ samples. These $`p`$ matrices
can then be input into the “fastlo” algorithm using the following steps.

1.  Create the vector $`\hat{IF}_{pgj}`$, the row means of the
    $`p^{th}`$ matrix. This is the equivalent of creating an average IF
    at distance pool $`p`$.
2.  Plot $`\hat{IF}_{p}`$ versus $`(IF_{pg} - \hat{IF_p})`$ for each
    sample $`j`$. This is equivalent to an MA plot at a genomic distance
    pool $`p`$.
3.  Fit a loess curve $`f(x)`$ to the plot.
4.  Subtract $`f(x)`$ from sample $`j`$.
5.  Repeat for all remaining replicates.
6.  Repeat until algorithm converges.

You can perform fastlo normalization on your data as follows:

\
[`data`](https://rdrr.io/r/utils/data.html)`(``"hicexp2"``)`\
`# perform fastlo normalization`\
`hicexp2`` ``<-`` `[`fastlo`](https://dozmorovlab.github.io/multiHiCcompare/reference/fastlo.md)`(``hicexp2``, verbose ``=`` ``FALSE``, parallel ``=`` ``FALSE``)`\
`# make MD plot`\
[`MD_hicexp`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_hicexp.md)`(``hicexp2``)`

![MD plots of all pairs of samples after fastlo
normalization](multiHiCcompare_files/figure-html/unnamed-chunk-13-1.png)

Again, the above MD plots show the normalized data.
[`fastlo()`](https://dozmorovlab.github.io/multiHiCcompare/reference/fastlo.md)
can also make use of parallelization to speed up computation speeds by
setting the `parallel` option to `TRUE`. The results of
[`fastlo()`](https://dozmorovlab.github.io/multiHiCcompare/reference/fastlo.md)
and
[`cyclic_loess()`](https://dozmorovlab.github.io/multiHiCcompare/reference/cyclic_loess.md)
may be slightly different, but both should result in the removal of
biases between Hi-C datasets.
[`fastlo()`](https://dozmorovlab.github.io/multiHiCcompare/reference/fastlo.md)
will have quicker run times compared to
[`cyclic_loess()`](https://dozmorovlab.github.io/multiHiCcompare/reference/cyclic_loess.md),
but
[`cyclic_loess()`](https://dozmorovlab.github.io/multiHiCcompare/reference/cyclic_loess.md)
will likely give a slightly better normalization.

### Difference Detection

`multiHiCcompare` provides two main ways to perform a differential
comparison between the groups or conditions of your Hi-C experiment. For
simple experiments where only a comparison between two groups is being
made, the
[`hic_exactTest()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_exactTest.md)
function can be used. For more complex experiments with covariates or
multiple groups, the
[`hic_glm()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)
function should be used. Both of these functions make use of the `edgeR`
package for fitting negative binomial models to the Hi-C data. For the
difference detection steps, `multiHiCcompare` first splits the data up
by distance using the progressive pooling described in the fastlo
section. Each distance pool is then treated similarly to an independent
RNA-seq data matrix on which `edgeR`’s functions are applied to fit the
specified model. This process is illustrated in Figure 1 below.

![Interaction frequencies at the same distance from several Hi-C
matrices are combined into one matrix for each
distance](multiHiCcompare_glm.png)

**Figure 1.** The off-diagonal analysis of multiple Hi-C replicates.
Dashed lines represent the off-diagonal vectors of interaction
frequencies at a given distance between interacting regions. Right:
Converted into a matrix format similar to RNA-seq data, IFs can be loess
normalized, variance across replicates can be estimated using an
empirical Bayes approach, and differences can be detected using
log-linear GLMs.

#### Exact Test

For simple Hi-C experiments the
[`hic_exactTest()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_exactTest.md)
function can be used as shown below:

\
`hicexp1`` ``<-`` `[`hic_exactTest`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_exactTest.md)`(``hicexp1``, p.method ``=`` ``'fdr'``, `\
`                         parallel ``=`` ``FALSE``)`\
\
`# plot results`\
[`MD_composite`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_composite.md)`(``hicexp1``)`

![MD plot of log fold changes between groups, significant differences
are
highlighted](multiHiCcompare_files/figure-html/unnamed-chunk-15-1.png)

The above composite MD plot displays where any significant differences
are detected between the two groups. This function can also be sped up
by using the `parallel` option. The results of the comparison are then
saved in the `comparison` slot of the `hicexp` object.

\
[`results`](https://dozmorovlab.github.io/multiHiCcompare/reference/results.md)`(``hicexp1``)`\
`#>          chr  region1  region2     D       logFC    logCPM      p.value`\
`#>        <num>    <int>    <int> <num>       <num>     <num>        <num>`\
`#>     1:    22 18000000 18000000     0 -0.09803090 11.110822 9.940325e-02`\
`#>     2:    22 18000000 18100000     1 -0.26233024  9.020973 2.308912e-02`\
`#>     3:    22 18000000 18200000     2  0.08201927  8.449552 3.915652e-01`\
`#>     4:    22 18000000 18300000     3 -0.03498514 10.242381 7.605133e-01`\
`#>     5:    22 18000000 18400000     4 -0.03062276  9.841726 7.907548e-01`\
`#>    ---                                                                 `\
`#> 41537:    22 51000000 51100000     1 -0.31358382  9.468209 8.142291e-05`\
`#> 41538:    22 51000000 51200000     2 -0.66785939  3.764147 4.879548e-02`\
`#> 41539:    22 51100000 51100000     0 -0.01537082 10.799182 8.119897e-01`\
`#> 41540:    22 51100000 51200000     1 -0.55268787  4.854752 1.732035e-02`\
`#> 41541:    22 51200000 51200000     0  0.45620739  3.650681 1.964183e-01`\
`#>               p.adj`\
`#>               <num>`\
`#>     1: 0.1826769120`\
`#>     2: 0.0560818062`\
`#>     3: 0.5193663631`\
`#>     4: 0.8777668856`\
`#>     5: 0.8942557116`\
`#>    ---             `\
`#> 41537: 0.0004357468`\
`#> 41538: 0.1037703075`\
`#> 41539: 0.8769489323`\
`#> 41540: 0.0450766247`\
`#> 41541: 0.3056092532`

In this `data.table` the first 3 columns represent the identity of the
interaction, then followed by the unit genomic distance (`D`), the log
fold change difference between the groups (`logFC`), the log counts per
million for the interaction (`logCPM`), the p-value and finally the
multiple testing correction p-value (`p.adj`). The type of multiple
testing applied can be changed using the `p.method` option. To view what
other adjustment methods are available look at the help for
[`?p.adjust`](https://rdrr.io/r/stats/p.adjust.html).

#### GLM Methods

For more complex Hi-C experiments the
[`hic_glm()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)
function must be used. To use this function, a design matrix must first
be created. Here use the `hicexp2` object with some covariates and
create the design matrix.

\
`batch`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``,``2``,``1``,``2``)`\
`# produce design matrix`\
`d`` ``<-`` `[`model.matrix`](https://rdrr.io/r/stats/model.matrix.html)`(``~`[`factor`](https://rdrr.io/r/base/factor.html)`(`[`meta`](https://dozmorovlab.github.io/multiHiCcompare/reference/meta.md)`(``hicexp2``)``$``group``)`` ``+`` `[`factor`](https://rdrr.io/r/base/factor.html)`(``batch``)``)`

The design matrix should contain the covariates of interest. Any
categorical variables should be entered as factors. Next, the comparison
of interest will need to be specified using either the `contrast` or the
`coef` option. For this example we are interested in the group
difference thus we can set `coef = 2` to test if the group effect is
equal to 0. For more information on using `contrast` and `coef` please
see the `edgeR` user manual. Now we are ready to perform the comparison.

\
`hicexp2`` ``<-`` `[`hic_glm`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)`(``hicexp2``, design ``=`` ``d``, coef ``=`` ``2``, method ``=`` ``"QLFTest"``, p.method ``=`` ``"fdr"``, parallel ``=`` ``FALSE``)`

There are three methods by which
[`hic_glm()`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)
can be performed. The default method is to use the `QLFTest` which makes
use of the quasi-likelihood model. It is recommended because of the
better control of false positives. Additionally, there is the `LRTest`
which conducts a likelihood ratio test. The final method is the `Treat`
method which conducts a test relative to a specified fold change
threshold. For this option, the `M` option will need to be used to
specify the log2 fold change threshold.

\
`# use Treat option`\
`hicexp2`` ``<-`` `[`hic_glm`](https://dozmorovlab.github.io/multiHiCcompare/reference/hic_glm.md)`(``hicexp2``, design ``=`` ``d``, coef ``=`` ``2``, method ``=`` ``"Treat"``, `\
`                  M ``=`` ``0.5``, p.method ``=`` ``"fdr"``, parallel ``=`` ``FALSE``)`

### Downstream analysis

For downstream analysis of the results of `multiHiCcompare`, you may
want to filter the results. This can be accomplished by using the
`topDirs` function. Setting the `return_df = 'pairedbed'` will return a
table of the interacting pairs filtered by your specifications.

\
`td`` ``<-`` `[`topDirs`](https://dozmorovlab.github.io/multiHiCcompare/reference/topDirs.md)`(``hicexp1``, logfc_cutoff ``=`` ``0.5``, logcpm_cutoff ``=`` ``0.5``,`\
`        p.adj_cutoff ``=`` ``0.2``, return_df ``=`` ``'pairedbed'``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``td``)`\
`#>      chr1   start1     end1   chr2   start2     end2     D   logFC  logCPM`\
`#>    <char>    <int>    <num> <char>    <int>    <num> <num>   <num>   <num>`\
`#> 1:  chr22 18100000 18199999  chr22 19700000 19799999    16 -1.0327  9.1936`\
`#> 2:  chr22 18100000 18199999  chr22 24100000 24199999    60 -1.6165  9.1021`\
`#> 3:  chr22 18400000 18499999  chr22 19800000 19899999    14 -0.8032  8.9416`\
`#> 4:  chr22 18800000 18899999  chr22 19200000 19299999     4 -0.5312  7.3833`\
`#> 5:  chr22 18800000 18899999  chr22 19900000 19999999    11 -0.8513  7.5965`\
`#> 6:  chr22 18900000 18999999  chr22 19600000 19699999     7 -0.5114 10.7802`\
`#>       p.value      p.adj`\
`#>         <num>      <num>`\
`#> 1: 1.2834e-04 0.01143300`\
`#> 2: 1.3149e-04 0.07958400`\
`#> 3: 7.1520e-04 0.02240500`\
`#> 4: 2.6833e-02 0.10480000`\
`#> 5: 3.3408e-02 0.19207000`\
`#> 6: 3.6954e-06 0.00051202`

Additionally, you can summarize the regions that were detected as
significant at least once by setting `return_df = 'bed'`.

\
`counts`` ``<-`` `[`topDirs`](https://dozmorovlab.github.io/multiHiCcompare/reference/topDirs.md)`(``hicexp1``, logfc_cutoff ``=`` ``0.5``, logcpm_cutoff ``=`` ``0.5``, `\
`                  p.adj_cutoff ``=`` ``0.2``, return_df ``=`` ``'bed'``, pval_aggregate ``=`` ``"max"``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``counts``)`\
`#>       chr    start      end count     avgD avgLogFC avgLogCPM avgP.adj`\
`#>    <char>    <int>    <num> <int>    <num>    <num>     <num>    <num>`\
`#> 1:  chr22 33500000 33599999    21 13.47619   0.7120    9.1601  0.18987`\
`#> 2:  chr22 34900000 34999999    17 14.52941   0.8842    9.4687  0.14774`\
`#> 3:  chr22 26400000 26499999    16 13.43750   0.7064    9.4765  0.18987`\
`#> 4:  chr22 33300000 33399999    16 12.12500   0.6360    9.5071  0.19769`\
`#> 5:  chr22 32800000 32899999    15 15.33333   0.8566    8.5110  0.17360`\
`#> 6:  chr22 33200000 33299999    14 13.21429   0.6209    9.2528  0.14906`

The resulting table when `return_df = 'bed'` is used can be input into
the following plot function to visualize the p-values of the top
differentially interacting regions (DIRs).

\
[`plot_pvals`](https://dozmorovlab.github.io/multiHiCcompare/reference/plot_pvals.md)`(``counts``)`

![Manhattan plot of p-values of the top differentially interacting
regions](multiHiCcompare_files/figure-html/unnamed-chunk-22-1.png)

Or to visualize the counts of the top DIRs.

\
[`plot_counts`](https://dozmorovlab.github.io/multiHiCcompare/reference/plot_counts.md)`(``counts``)`

![Manhattan plot of the number of differential interactions of the top
differentially interacting
regions](multiHiCcompare_files/figure-html/unnamed-chunk-23-1.png)

### Other functions

There are several other functions included in `multiHiCcompare`.
[`manhattan_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/manhattan_hicexp.md)
produces a Manhattan plot for the results of a comparison to identify
“hotspot” regions of the genome where large numbers of significant
differences are found.

\
[`manhattan_hicexp`](https://dozmorovlab.github.io/multiHiCcompare/reference/manhattan_hicexp.md)`(``hicexp1``, pval_aggregate ``=`` ``"standard"``)`

![Manhattan plot of p-values of all interactions on chromosome
22](multiHiCcompare_files/figure-html/unnamed-chunk-24-1.png)

There is also the MD plotting function
[`MD_hicexp()`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_hicexp.md)
which will plot MD plots for each unique pair of samples in the `hicexp`
object.

\
[`MD_hicexp`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_hicexp.md)`(``hicexp1``, prow ``=`` ``2``, pcol ``=`` ``3``)`

![MD plots of all pairs of samples in two rows and three
columns](multiHiCcompare_files/figure-html/unnamed-chunk-25-1.png)

The
[`MD_composite()`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_composite.md)
function will plot a composite MD plot of the results of a comparison
where the significant differences are highlighted.

\
[`MD_composite`](https://dozmorovlab.github.io/multiHiCcompare/reference/MD_composite.md)`(``hicexp1``)`

![MD plot of log fold changes between groups, significant differences
are
highlighted](multiHiCcompare_files/figure-html/unnamed-chunk-26-1.png)

## Session Info

    #> R version 4.6.2 (2026-10-29)
    #> Platform: x86_64-pc-linux-gnu
    #> Running under: Ubuntu 26.04.1 LTS
    #> 
    #> Matrix products: default
    #> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    #> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    #> 
    #> locale:
    #>  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
    #>  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
    #>  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
    #>  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
    #>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    #> [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
    #> 
    #> time zone: Etc/UTC
    #> tzcode source: system (glibc)
    #> 
    #> attached base packages:
    #> [1] stats     graphics  grDevices utils     datasets  methods   base     
    #> 
    #> other attached packages:
    #> [1] multiHiCcompare_1.33.1 BiocStyle_2.42.2      
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] sass_0.5.0           generics_0.1.4       KernSmooth_2.23-27  
    #>  [4] digest_0.6.39        magrittr_2.0.5       grid_4.6.2          
    #>  [7] RColorBrewer_1.1-3   evaluate_1.0.5       calibrate_1.7.7     
    #> [10] bookdown_0.48        fastmap_1.2.0        jsonlite_2.0.0      
    #> [13] limma_4.0.1          BiocManager_1.30.27  scales_1.4.0        
    #> [16] pbapply_1.7-5        codetools_0.2-20     textshaping_1.1.0   
    #> [19] jquerylib_0.1.4      cli_3.6.6            rlang_1.3.0         
    #> [22] splines_4.6.2        cachem_1.1.0         yaml_2.3.12         
    #> [25] otel_0.3.0           tools_4.6.2          parallel_4.6.2      
    #> [28] BiocParallel_1.48.1  dplyr_1.2.1          BiocGenerics_0.60.1 
    #> [31] vctrs_0.7.4          R6_2.6.1             stats4_4.6.2        
    #> [34] lifecycle_1.0.5      Seqinfo_1.4.0        S4Vectors_0.52.2    
    #> [37] edgeR_5.0.1          fs_2.1.0             htmlwidgets_1.6.4   
    #> [40] IRanges_2.48.0       MASS_7.3-66          ragg_1.6.0          
    #> [43] pkgconfig_2.0.3      desc_1.4.3           qqman_0.1.9         
    #> [46] gtable_0.3.6         pkgdown_2.2.1        bslib_0.12.0        
    #> [49] pillar_1.11.1        data.table_1.18.6.1  glue_1.8.1          
    #> [52] statmod_1.5.3        systemfonts_1.3.6    xfun_0.63           
    #> [55] tibble_3.3.1         GenomicRanges_1.66.0 tidyselect_1.2.1    
    #> [58] knitr_1.52           farver_2.1.2         htmltools_0.5.9     
    #> [61] rmarkdown_2.32       pheatmap_1.0.13      compiler_4.6.2
