#' Make Hi-C experiment object from data
#' 
#' @export
#' @importFrom dplyr full_join left_join
#' @import data.table
#' 
#' @param ... Hi-C data. Data must be in sparse upper triangular 
#'     format with 4 columns: chr, region1, region2, IF or
#'     in 7 column BEDPE format with columns chr, start1, 
#'     end1, chr, start2, end2, IF. Chromosome names must be 
#'     numbers, X, or Y, with or without "chr". X and Y are 
#'     stored as 23 and 24. Only interactions within 
#'     chromosomes are used.
#' @param data_list Alternate way to enter data. If you have
#'     your Hi-C data in the form of a list already with each
#'     entry of the list representing a sample use this option.
#' @param groups A vector of the experimental groups 
#'     corresponding to each Hi-C data object entered.
#'     If it is not in factor form when entered it will
#'     be converted to a factor. The first level of the 
#'     factor is the reference group, see ?hic_exactTest.
#' @param covariates Optional data.frame containing 
#'     covariate information for your Hi-C experiment.
#'     Some examples are enzyme used, batch number, etc.
#'     Should have the same number of rows as the number
#'     of Hi-C data objects entered and columns corresponding
#'     to covariates. 
#' @param remove_zeros Logical, should rows with 1 or more
#'     zero IF values be removed?
#' @param zero.p The proportion of zeros in a row to filter by. 
#'     If the proportion of zeros in a row is > zero.p
#'     the row will be filtered out, i.e. zero.p = 1 means
#'     nothing is filtered based on zeros and zero.p = 0 
#'     will filter rows that have any zeros.
#' @param A.min The minimum average expression value
#'     (row mean) for an interaction pair. If the 
#'     interaction pair has an average expression 
#'     value less than or equal to A.min the row will 
#'     be filtered out.
#' @param filter Logical, should filtering be performed?
#'     Defaults to TRUE. If TRUE it will filter out
#'     the interactions that have low average IFs
#'     or large numbers of 0 IF values. As these
#'     interactions are not very interesting and
#'     are commonly false positives during difference
#'     detection it is better to remove them from
#'     the dataset. Additionally, filtering will
#'     help speed up the run time of multiHiCcompare. 
#'     Filtering can be performed before or after 
#'     normalization, however the best computational
#'     speed gain will occur when filtering is done
#'     before normalization. Filtering parameters
#'     are controlled by the zero.p and A.min options.
#' @param remove.regions A GenomicRanges object indicating
#'     specific regions to be filtered out. By default
#'     this is the hg19 centromeric, gvar, and stalk
#'     regions. Also included in the package is
#'     hg38_cyto. If your data is not hg19 you will 
#'     need to substitute this file. Chromosome names can
#'     be with or without "chr". To choose not to filter any
#'     regions set remove.regions = NULL. NOTE:
#'     if you set filter = FALSE these regions will NOT
#'     be removed. This occurs in conjuction with the 
#'     filtering step.
#' @details Use this function to create a hicexp object for
#'     analysis in multiHiCcompare. Filtering can also be 
#'     performed in this step if the filter option is 
#'     set to TRUE. Filtering parameters are controlled
#'     by the zero.p and A.min options.
#'     
#' @return A hicexp object.
#' @examples 
#' # load data in sparse upper triangular format
#' data("HCT116_r1", "HCT116_r2", "HCT116_r3", "HCT116_r4", 
#'     "HCT116_r5", "HCT116_r6")
#' # make groups & covariate input
#' groups <- factor(c(1, 1, 1, 2, 2, 2))
#' covariates <- data.frame(enzyme = factor(c('mboi', 'mboi', 'mboi',
#'  'dpnii', 'dpnii', 'dpnii')), batch = c(1, 2, 1, 2, 1, 2))
#' # make the hicexp object
#' hicexp <- make_hicexp(HCT116_r1, HCT116_r2, HCT116_r3, HCT116_r4,
#'      HCT116_r5, HCT116_r6, groups = groups, 
#'      covariates = covariates)


make_hicexp <- function(..., data_list = NA, groups, covariates = NULL, 
                        remove_zeros = FALSE,
                        zero.p = 0.8, A.min = 5, filter = TRUE, 
                        remove.regions = multiHiCcompare::hg19_cyto) {
  if (!is.na(data_list[1])) {
    tabs <- data_list
  } else {
    tabs <- list(...)
  }
  # check for correct input
  if (length(tabs) < 2) {
    stop("Enter at least two Hi-C data objects")
  }
  if (!all(vapply(tabs, function(x) isTRUE(ncol(x) %in% c(4, 7)), logical(1)))) {
    stop("You must enter data in 4 column sparse matrix format
         or in 7 column BEDPE format.")
  }
  # convert groups to a factor if it is not already
  if (!is.factor(groups)) {
    groups <- as.factor(groups)
  }
  if (length(groups) != length(tabs)) {
    stop("Length of groups must equal the number of Hi-C data objects entered")
  }
  if (any(table(groups) < 2)) {
    warning("Each experimental condition should have at least 2 samples. 
            If you have less than 2 samples per group use HiCcompare instead")
  }
  if (!is.null(covariates)) {
    # check for data.frame
    if (!is(covariates, "data.frame")) {
      stop("Enter a data.frame for covariates")
    }
    if (nrow(covariates) != length(tabs)) {
      stop("Number of rows in covariates should correspond to number 
           of Hi-C data objects entered")
    }
  }
  if (zero.p < 0 | zero.p > 1) {
    stop("zero.p must be in [0,1]")
  }
  if (A.min < 0) {
    stop("A.min must be >= 0")
  }
  
  # use chr, region1, region2, IF columns in all datasets
  n_rows <- sum(vapply(tabs, nrow, numeric(1)))
  tabs <- lapply(tabs, .format_columns)
  n_trans <- n_rows - sum(vapply(tabs, nrow, numeric(1)))
  if (n_trans > 0) {
    warning("Removed ", n_trans, " interactions between different chromosomes, ",
            "only interactions within chromosomes can be analyzed")
  }
  tabs <- .format_chr(tabs)
  tabs <- lapply(tabs, .format_triangle)
  
  # combine datasets, interactions absent in a dataset have IF = 0
  IFs <- paste0("IF", seq_along(tabs))
  for (i in seq_along(tabs)) {
    data.table::setnames(tabs[[i]], "IF", IFs[i])
  }
  hic_table <- Reduce(function(x, y) {
    dplyr::full_join(x, y, by = c("chr", "region1", "region2"))
  }, tabs)
  hic_table <- data.table::as.data.table(hic_table)
  for (i in IFs) {
    data.table::set(hic_table, which(is.na(hic_table[[i]])), i, 0)
  }
  
  # calculate resolution and check that it is the same in all datasets. Do not
  # check datasets with a few regions, they may be far from each other by chance
  resolution <- .get_resolution(hic_table)
  tab_resolution <- vapply(tabs, .get_resolution, numeric(1), min_regions = 10)
  if (!all(tab_resolution == resolution, na.rm = TRUE)) {
    stop("Resolution and positions of genomic bins must be equal in all datasets. ",
         "Detected resolutions: ", 
         toString(format(tab_resolution, scientific = FALSE, trim = TRUE)))
  }
  # add unit distance, arrange columns, and sort
  hic_table[, `:=`(D, (region2 - region1) / resolution)]
  data.table::setcolorder(hic_table, c("chr", "region1", "region2", "D", IFs))
  data.table::setorder(hic_table, chr, region1, region2)
  
  # remove rows with 0's
  if (remove_zeros) {
    keep <- rowSums(hic_table[, IFs, with = FALSE] == 0) == 0 
    hic_table <- hic_table[keep,]
  }
  
  # make metadata 
  metadata <- data.frame(group = groups)
  row.names(metadata) <- paste0("Sample", 1:length(groups))
  if (!is.null(covariates)) {
    metadata <- cbind(metadata, covariates)
  }
  
  # put into hicexp object
  experiment <- new("Hicexp", hic_table = hic_table, 
                    comparison = data.table::data.table(), 
                    metadata = metadata, resolution = resolution, 
                    normalized = FALSE)
  
  # filter
  if (filter) {
    experiment <- hic_filter(experiment, zero.p = zero.p, A.min = A.min, 
                             remove.regions = remove.regions)
  }
  
  return(experiment)
}


# background functions

# Convert a dataset to a data.table with chr, region1, region2, IF columns. Only
# interactions within chromosomes are kept if the data is in the BEDPE format
.format_columns <- function(tab) {
  # makes a copy, the input data are not modified
  tab <- data.table::as.data.table(tab)
  if (ncol(tab) == 7) {
    cis <- as.character(tab[[1]]) == as.character(tab[[4]])
    tab <- tab[cis, c(1, 2, 5, 7), with = FALSE]
  }
  data.table::setnames(tab, c("chr", "region1", "region2", "IF"))
  if (anyNA(tab$region1) || anyNA(tab$region2)) {
    stop("Hi-C data have missing positions of regions")
  }
  return(tab)
}

# Convert chromosome names to numbers, using the same rules in all datasets
.format_chr <- function(tabs) {
  chr_names <- unique(unlist(lapply(tabs, function(x) as.character(unique(x$chr)))))
  chr_numbers <- .chr_number(chr_names)
  not_converted <- chr_names[is.na(chr_numbers)]
  if (any(grepl("^(chr)?[XY]$", not_converted, ignore.case = TRUE))) {
    stop("Chromosomes X and Y are stored as 23 and 24, but the data have other ",
         "chromosomes with these numbers. Rename X and Y to unused numbers")
  }
  if (length(not_converted) > 0) {
    problem <- paste0("Chromosome names must be numbers, X, or Y, with or without ",
                      "'chr'. Not supported: ", toString(not_converted, width = 200))
    if (all(is.na(chr_numbers))) {
      stop(problem)
    }
    warning(problem, ". Interactions on these chromosomes were removed")
  }
  lapply(tabs, function(x) {
    x$chr <- chr_numbers[match(as.character(x$chr), chr_names)]
    x[!is.na(x$chr), ]
  })
}

# Make sure that each interaction is present once and region1 <= region2
.format_triangle <- function(tab) {
  interaction <- c("chr", "region1", "region2")
  several_IFs <- anyDuplicated(tab, by = interaction) > 0
  if (!several_IFs && any(tab$region1 > tab$region2)) {
    tab[, c("region1", "region2") := list(pmin(region1, region2), 
                                          pmax(region1, region2))]
    # both triangles of a symmetric matrix have the same IFs, except rounding
    IFs <- tab[, list(lowest = min(IF), highest = max(IF)), by = interaction]
    several_IFs <- any(IFs$highest - IFs$lowest > 1e-6 * abs(IFs$highest), na.rm = TRUE)
    tab <- unique(tab, by = interaction)
  }
  if (several_IFs) {
    stop("Hi-C data have several IFs for the same pair of regions. ",
         "Enter one IF for each interaction")
  }
  return(tab)
}

# Resolution is the greatest common divisor of distances between regions. It does
# not require adjacent regions, which can be absent in sparse data
.get_resolution <- function(tab, min_regions = 2) {
  regions <- sort(unique(c(tab$region1, tab$region2)))
  if (length(regions) < min_regions) {
    return(NA_real_)
  }
  gcd <- function(a, b) if (b == 0) a else gcd(b, a %% b)
  Reduce(gcd, unique(diff(regions)))
}
