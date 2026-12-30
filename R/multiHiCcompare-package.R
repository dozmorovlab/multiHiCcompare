#' multiHiCcompare: normalization and comparison of multiple Hi-C datasets
#'
#' multiHiCcompare provides functions for the joint normalization and detection
#' of differential chromatin interactions in Hi-C experiments with two or more
#' groups and multiple samples per group. The analysis includes the following
#' steps:
#' 
#' \itemize{
#'   \item \code{\link{make_hicexp}} combines sparse Hi-C matrices into a 
#'     \code{Hicexp} object and filters interactions.
#'   \item \code{\link{cyclic_loess}} or \code{\link{fastlo}} jointly normalize
#'     the data.
#'   \item \code{\link{hic_exactTest}} or \code{\link{hic_glm}} detect
#'     differential interactions.
#'   \item \code{\link{topDirs}}, \code{\link{manhattan_hicexp}}, and other
#'     functions summarize, visualize, and export the results.
#' }
#' 
#' To learn more, start with the vignettes:
#' \code{browseVignettes("multiHiCcompare")}
"_PACKAGE"

# column names used in non-standard evaluation
utils::globalVariables(c("avgP.adj", "chr", "count", "D", "IF", "logCPM", "p.adj", 
                         "region1", "region2", "start"))
