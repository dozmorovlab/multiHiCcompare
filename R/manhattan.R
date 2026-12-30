#' Manhattan plot function for results of multiHiCcompare
#' 
#' @param hicexp A hicexp object that has had differences
#'     detected
#' @param pval_aggregate string denoting the p-value method to
#'     use for plotting. Options are "standard" (Default), "fisher",
#'     "sidak", and "count". "standard" plots a manhattan plot
#'     using all individual p-values (slow for large datasets).  
#'     "fisher", or "sidak" methods use the Fisher's
#'     or the Sidak method, respectively, for combining p-values
#'     for each region which are then plotted on the -log10(p-value) Y-axis.
#'     "count" summarizes the number of times a region was detected as 
#'     significant (see "p.adj_cutoff" parameter), plotted on Y-axis. The higher
#'     the dots are, the more significant/more frequent a region was 
#'     detected as significantly differentially interacting. See ?topDirs
#' @param return_df Logical, should the data.frame used to
#'     generate the plot be returned?
#' @param p.adj_cutoff The adjusted p-value cutoff to be used for 
#'     calling an interaction significant. This is
#'     only used if pval_aggregate = 'count'. Defaults to 
#'     0.05.
#' @param plot.chr A numeric value indicating a specific
#'     chromosome number to subset the plot to. Defaults
#'     to NA indicating that all chromosomes will be plotted.
#' @details This function is used to create a manhattan
#'     plot for the significance of all genomic regions 
#'     in the dataset. These correspond to the rows (or columns)
#'     of the upper triangle of the full Hi-C matrix. Each genomic
#'     region of the Hi-C dataset has multiple interactions it
#'     is involved in and the significance of all of these can 
#'     be visualized with \code{pval_aggregate = "standard"}. 
#'     Alternatively the p-values for all these interactions
#'     can be combined using either Fisher's, or the
#'     Sidak method of combining p-values. Additionally
#'     the "count" option will plot based on the number of times
#'     each region was found to be involved in a signficantly 
#'     different interaction. The 
#'     manhattan plot can be used to identify "hotspot"
#'     regions of the genome where major differences
#'     seem to be located based on the results of a multiHiCcompare
#'     analysis.
#' @return A manhattan plot and optionally the data.frame used
#'     to generate the manhattan plot.
#' @importFrom qqman manhattan
#' @export
#' @examples
#' data("hicexp_diff")
#' manhattan_hicexp(hicexp_diff, pval_aggregate = "fisher")


manhattan_hicexp <- function(hicexp, pval_aggregate = "standard", return_df = FALSE, 
                             p.adj_cutoff = 0.05, plot.chr = NA) {
  # check input
  pval_aggregate <- match.arg(pval_aggregate, c("standard", "fisher", "sidak", "count"), 
                              several.ok = FALSE)
  # check that data has been compared
  if (nrow(results(hicexp)) < 1) {
    stop("Differences must be detected before making a manhattan plot.")
  }
  .check_plot_chr(plot.chr, results(hicexp)$chr)
  
  # interactions of each region
  regions <- .split_regions(results(hicexp))
  # subset by chr if option is not NA
  if (!is.na(plot.chr)) {
    regions <- regions[regions$chr == plot.chr, ]
  }
  
  # make data.frame for plotting
  if (pval_aggregate == "standard") {
    man.df <- data.frame(BP = regions$start, CHR = regions$chr, 
                         P = .nonzero(regions$p.adj),
                         SNP = paste0(regions$chr, ":", regions$region1, "-", regions$region2))
  } else {
    man.df <- regions[, list(P = if (pval_aggregate == "count") {
      sum(p.adj <= p.adj_cutoff)
    } else {
      .combine_pvals(p.adj, pval_aggregate)
    }), keyby = list(CHR = chr, BP = start)]
    man.df <- as.data.frame(man.df)
    man.df$SNP <- paste0(man.df$CHR, ":", man.df$BP)
  }
  
  # plot
  if (pval_aggregate == "count") {
    .manhattan_counts(man.df)
    colnames(man.df)[3] <- "count"
  } else {
    .manhattan(man.df)
  }
  
  # return man.df if requested
  if (return_df) {
    return(man.df)
  } 
}


#' Plot the p-value results from topDirs
#' 
#' @export
#' @param dirs The output of the topDirs function when the return_df 
#'     option is set to "bed". 
#' @param plot.chr A numeric value indicating a specific
#'     chromosome number to subset the plot to. Defaults
#'     to NA indicating that all chromosomes will be plotted.
#' @return A plot.
#' @examples 
#' data('hicexp_diff')
#' dirs <- topDirs(hicexp_diff, return_df = 'bed')
#' plot_pvals(dirs)

plot_pvals <- function(dirs, plot.chr = NA) {
  # plot combined p-value manhattan plots
  .manhattan(.format_dirs(dirs, "avgP.adj", plot.chr))
}


#' Plot the count results from topDirs
#' 
#' @export
#' @param dirs The output of the topDirs function when the return_df 
#'     option is set to "bed". 
#' @param plot.chr A numeric value indicating a specific
#'     chromosome number to subset the plot to. Defaults
#'     to NA indicating that all chromosomes will be plotted.
#' @return A plot.
#' @examples 
#' data('hicexp_diff')
#' dirs <- topDirs(hicexp_diff, return_df = 'bed')
#' plot_counts(dirs)

plot_counts <- function(dirs, plot.chr = NA) {
  .manhattan_counts(.format_dirs(dirs, "count", plot.chr))
}


# background functions

# Make data.frame for plotting a column of the topDirs results
.format_dirs <- function(dirs, column, plot.chr) {
  # check input
  if (!all(c("chr", "start", "end", column) %in% names(dirs))) {
    stop("Use only the output of topDirs() where return_df = 'bed' for this function")
  }
  if (nrow(dirs) < 1) {
    stop("There are no regions to plot, use less strict cutoffs in topDirs()")
  }
  df <- data.frame(CHR = .chr_number(dirs$chr), BP = dirs$start, 
                   P = as.numeric(dirs[[column]]),
                   SNP = paste0(dirs$chr, ":", dirs$start, "-", dirs$end))
  .check_plot_chr(plot.chr, df$CHR)
  # subset if plot.chr is not NA
  if (!is.na(plot.chr)) {
    df <- df[df$CHR == plot.chr, ]
  }
  return(df)
}

# Check the chromosome selected for plotting
.check_plot_chr <- function(plot.chr, chr) {
  if (!is.na(plot.chr)) {
    if (!is.numeric(plot.chr)) {
      stop("plot.chr must be either NA or a numeric value.")
    }
    if (!(plot.chr %in% chr)) {
      stop("The chr chosen as a subset must exist in the data object")
    }
  }
}

# Manhattan plot without significance lines
.manhattan <- function(df, ...) {
  suppressWarnings(qqman::manhattan(df, suggestiveline = FALSE, 
                                    genomewideline = FALSE, ...))
}

# Manhattan plot of counts instead of -log10(p-values)
.manhattan_counts <- function(df) {
  .manhattan(df, logp = FALSE, ylab = "Number of times significant", 
             ylim = c(0, max(df$P) + 1))
}
