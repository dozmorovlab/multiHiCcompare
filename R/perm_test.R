#' Perform a permutation test to check enrichment of a genomic
#'     feature with DIRs detected by multiHiCcompare
#'    
#' @param hicexp A Hicexp object which has been compared.  
#' @param feature A GRanges object containing locations for
#'     a genomic feature you would like to test for enrichment
#'     in the differentially interacting regions (DIRs). 
#'     Chromosome names can be with or without "chr".
#' @param p.adj_cutoff The adjusted p-value cutoff for
#'      declaring a region significant. See ?topDirs for
#'      more information. Defaults to 10^-10
#' @param logfc_cutoff The log fold change cutoff for
#'      a region to be declared significant. See ?topDirs
#'      for more information. Defaults to 1.
#' @param num.perm The number of permutations to run.
#'      Defaults to 1000. 
#' @param pval_aggregate Method to aggregate region-specific p-values,
#'      see ?topDirs. It does not affect the permutation p-value.
#' @details The number of overlaps between the feature and DIRs is
#'      compared with the numbers of overlaps for the same number of 
#'      regions randomly selected from all regions tested for differences.
#'      The p-value is the proportion of permutations, including the
#'      observed one, with at least as many overlaps as observed.
#' @return The permutation p-value
#' @export
#' @examples 
#' data("hicexp_diff")
#' data("hg19_cyto")
#' perm_test(hicexp_diff, hg19_cyto, p.adj_cutoff = 0.01, num.perm = 100)

perm_test <- function(hicexp, feature, p.adj_cutoff = 10^-10, logfc_cutoff = 1, num.perm = 1000, pval_aggregate = "max") {
  # check that feature is a GRanges object
  if (!is(feature, "GRanges")) {
    stop("feature must be a GRanges object")
  }
  
  # differentially interacting regions
  dirs <- topDirs(hicexp, logfc_cutoff = logfc_cutoff, p.adj_cutoff = p.adj_cutoff, 
                  return_df = 'bed', pval_aggregate = pval_aggregate) 
  # background, all tested regions
  regions <- topDirs(hicexp, logfc_cutoff = 0, logcpm_cutoff = -Inf,
                     D_cutoff = 0, p.adj_cutoff = 1, return_df = 'bed') 
  regions <- regions[order(chr, start), ]
  
  # overlaps between the feature and each region
  olaps <- .count_overlaps(.chr_number(regions$chr), regions$start, regions$end, feature)
  is_dir <- paste(regions$chr, regions$start) %in% paste(dirs$chr, dirs$start)
  sample.size <- sum(is_dir) # Number of DIRs
  n.olap      <- sum(olaps[is_dir]) # How many times they overlap with the feature
  message("There are ", n.olap, " overlaps between your genomic feature and the significant regions")
  
  # If 0 overlaps return p-value of 1
  if (n.olap < 1) {
    return(1)
  }
  
  # perform permutation test, count overlaps for random regions
  num.olap <- replicate(num.perm, sum(olaps[sample(length(olaps), sample.size)]))
  # Calculate permutation p-value, ties count as evidence against enrichment
  p.value <- (sum(num.olap >= n.olap) + 1) / (num.perm + 1)
  return(p.value)
}
