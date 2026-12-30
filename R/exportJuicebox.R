#' Export multiHiCcompare results for visualization in Juicebox
#' 
#' @param hicexp A hicexp object which has been compared.
#' @param logfc_cutoff The logFC value you wish to filter
#'    by. Defaults to 1. If several coefficients or contrasts
#'    were tested together, at least one logFC should pass 
#'    the cutoff.
#' @param logcpm_cutoff The logCPM cutoff you wish to
#'    filter by. Defaults to 1.
#' @param p.adj_cutoff The adjusted p-value cutoff you wish to filter
#'    by. Defaults to 0.01.
#' @param D_cutoff The distance cutoff you wish to filter
#'    by. Interactions with a D < D_cutoff will be filtered.
#'    Defaults to 1. 
#' @param file_name The file name of the text file to be saved.
#' @param color A decimal RGB color code. Should be a character
#'     value in form of "0,0,255". Defaults to color code for
#'     blue. This will determine the color of the annotations
#'     on the Juicebox heatmap. 
#' @param chrXY Logical, should chromosomes 23 and 24 be exported
#'     as chrX and chrY? Defaults to TRUE, unless the data include
#'     higher chromosome numbers, i.e., the genome has more 
#'     autosomes. 
#' @details This function is meant to filter the results of
#'     multiHiCcompare and export the significant 
#'     differentially interacting regions into a text file which
#'     can be imported into Juicebox as a 2D annotations file. This
#'     will allow you to visualize where your DIRs occur on the heatmap
#'     of the interactions. Please see the included vignette on using
#'     Juicebox to visualize multiHiCcompare results. This can be accessed
#'     with browseVignettes("multiHiCcompare"). The annotations used in 
#'     the vignette are in the "extdata/rao2017Annotations.txt" file 
#'     of the package.
#' @return A text file containing annotations for input into Juicebox.
#' @export
#' @examples 
#' data('hicexp_diff')
#' exportJuicebox(hicexp_diff, file_name = tempfile(fileext = ".txt")) 

exportJuicebox <- function(hicexp, logfc_cutoff = 1, logcpm_cutoff = 1, p.adj_cutoff = 0.01,
                           D_cutoff = 1, file_name = "juiceboxAnnotations.txt",
                           color = "0,0,255", chrXY = max(results(hicexp)$chr) <= 24) {
  # filter interactions
  res <- .filter_results(hicexp, logfc_cutoff, logcpm_cutoff, p.adj_cutoff, D_cutoff)
  # names of sex chromosomes should match the .hic file
  chr <- sprintf("chr%s", res$chr)
  if (chrXY && any(res$chr %in% c(23, 24))) {
    message("Chromosomes 23 and 24 are exported as chrX and chrY")
    chr[res$chr == 23] <- "chrX"
    chr[res$chr == 24] <- "chrY"
  }
  # Juicebox cannot read coordinates in scientific notation, e.g., 1e+06
  coordinate <- function(x) format(x, scientific = FALSE, trim = TRUE)
  res <- data.frame(chr1 = chr, 
                    x1 = coordinate(res$region1), 
                    x2 = coordinate(res$region1 + resolution(hicexp)),
                    chr2 = chr, 
                    y1 = coordinate(res$region2), 
                    y2 = coordinate(res$region2 + resolution(hicexp)),
                    color = rep(color, nrow(res)), 
                    comment = rep("significant differentially interacting region", nrow(res)))
  write.table(res, file = file_name, quote = FALSE, sep = '\t', row.names = FALSE, col.names = TRUE)
}
