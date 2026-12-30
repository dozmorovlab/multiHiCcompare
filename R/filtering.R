#' Perform filtering on a Hi-C experiment
#' 
#' @param hicexp A hicexp object.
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
#' @param remove.regions A GenomicRanges object indicating
#'     specific regions to be filtered out. By default
#'     this is the hg19 centromeric, gvar, and stalk
#'     regions. Also included in the package is
#'     hg38_cyto. If your data is not hg19 you will 
#'     need to substitute this file. Chromosome names can
#'     be with or without "chr". To choose not to filter any
#'     regions set remove.regions = NULL.
#' @details This function is used to filter out
#'     the interactions that have low average IFs
#'     or large numbers of 0 IF values. If you have
#'     already performed filtering when making your
#'     hicexp object do not use this again. As these
#'     interactions are not very interesting and
#'     are commonly false positives during difference
#'     detection it is better to remove them from
#'     the dataset. Additionally, filtering will
#'     help speed up the run time of multiHiCcompare. 
#'     Filtering can be performed before or after 
#'     normalization, however the best computational
#'     speed gain will occur when filtering is done
#'     before normalization.
#' @return A hicexp object.
#' @export
#' @importFrom GenomicRanges makeGRangesFromDataFrame countOverlaps
#' @examples 
#' data("hicexp2")
#' hicexp2 <- hic_filter(hicexp2)

hic_filter <- function(hicexp, zero.p = 0.8, A.min = 5, 
                       remove.regions = multiHiCcompare::hg19_cyto) {
  if (zero.p < 0 || zero.p > 1) {
    stop("zero.p must be in [0,1]")
  }
  if (A.min < 0) {
    stop("A.min must be >= 0")
  }
  tab <- hic_table(hicexp)
  # make matrix of IFs
  IF_mat <- as.matrix(tab[, -c("chr", "region1", "region2", "D"), with = FALSE])
  # filter by Avg expression of interacting pair
  keep.A <- rowMeans(IF_mat) > A.min
  # filter by proportion of zero IFs for each interaction pair
  zeros <- rowSums(IF_mat == 0) / ncol(IF_mat) # proportion of zeros by row
  keep.z <- zeros <= zero.p
  # filter table
  tab <- tab[keep.A & keep.z,]
  
  # filter out interactions with one or both regions in remove.regions
  if (!is.null(remove.regions) && nrow(tab) > 0) {
    width <- resolution(hicexp) - 1
    remove <- .count_overlaps(tab$chr, tab$region1, tab$region1 + width, remove.regions) > 0 |
      .count_overlaps(tab$chr, tab$region2, tab$region2 + width, remove.regions) > 0
    message("Removed ", sum(remove), " of ", nrow(tab), " interactions overlapping ",
            "remove.regions")
    if (identical(remove.regions, multiHiCcompare::hg19_cyto)) {
      message("Default remove.regions are hg19 centromeric, gvar, and stalk regions, ",
              "change them if your data are not on hg19")
    }
    tab <- tab[!remove,]
  }
  if (nrow(tab) == 0) {
    warning("No interactions left after filtering, check zero.p, A.min, and remove.regions")
  }
  
  slot(hicexp, "hic_table") <- tab
  return(hicexp)
}
