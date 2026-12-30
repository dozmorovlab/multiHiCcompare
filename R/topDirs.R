#' Filter results of multiHiCcompare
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
#' @param return_df The format for the data.frame returned
#'    by the function. Options are "bed" and "pairedbed" (Default).
#' @param pval_aggregate Method to aggregate region-specific p-values.
#' If a region differentially interacts with several other regions,
#' the adjusted p-values are aggregated using a 'max' method (Default, 
#' select maximum p-value, most conservative), or the Fisher ('fisher')
#' or Sidak ('sidak') methods.
#' @details This function is meant to filter the results of
#'     multiHiCcompare. The top differentially interacting 
#'     regions (DIRs) can be returned by using this function.
#'     When the return_df = "bed" option is set the resulting
#'     data.frame can be input into the plot_pvals or plot_counts
#'     functions to visualize the top DIRs. 
#' @return A data.table containing the filtered results.
#' @export
#' @examples 
#' data('hicexp_diff')
#' topDirs(hicexp_diff)

topDirs <- function(hicexp, logfc_cutoff = 1, logcpm_cutoff = 1, p.adj_cutoff = 0.01,
                    D_cutoff = 1, return_df = "pairedbed", pval_aggregate = "max") { 
  # check input
  return_df <- match.arg(return_df, c("bed", "pairedbed"), 
                         several.ok = FALSE)
  pval_aggregate <- match.arg(pval_aggregate, c("max", "fisher", "sidak"),
                              several.ok = FALSE)
  
  # filter interactions
  res <- .filter_results(hicexp, logfc_cutoff, logcpm_cutoff, p.adj_cutoff, D_cutoff)
  logFC_cols <- .logFC_names(res)
  width <- resolution(hicexp) - 1
  
  # if pairedbed just need to reformat
  if (return_df == "pairedbed") {
    chr <- sprintf("chr%s", res$chr)
    res <- cbind(data.table::data.table(chr1 = chr, start1 = res$region1, 
                                        end1 = res$region1 + width,
                                        chr2 = chr, start2 = res$region2, 
                                        end2 = res$region2 + width),
                 res[, c("D", logFC_cols, "logCPM", "p.value", "p.adj"), with = FALSE])
  }
  
  # if BED need to aggregate interactions of each region
  if (return_df == "bed") {
    res <- .split_regions(res)[, c(list(count = .N, avgD = mean(D)), 
                                   lapply(.SD, mean),
                                   list(avgLogCPM = mean(logCPM),
                                        avgP.adj = .combine_pvals(p.adj, pval_aggregate))),
                               by = list(chr, start), .SDcols = logFC_cols]
    data.table::setorder(res, -count, chr, start)
    res$chr <- sprintf("chr%s", res$chr)
    res$end <- res$start + width
    data.table::setcolorder(res, c("chr", "start", "end"))
    data.table::setnames(res, logFC_cols, sub("^logFC", "avgLogFC", logFC_cols))
  }
  
  # round p-values, logFC, and logCPM
  digits <- grep("p.value|p.adj|avgP.adj", names(res), value = TRUE)
  res[, (digits) := lapply(.SD, signif, digits = 5), .SDcols = digits]
  digits <- grep("logFC|logCPM", names(res), value = TRUE, ignore.case = TRUE)
  res[, (digits) := lapply(.SD, round, digits = 4), .SDcols = digits]
  
  return(res[])
}
