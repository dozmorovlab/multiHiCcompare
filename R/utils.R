# Internal functions shared by several exported functions

# Convert chromosome names, with or without "chr", to the numbers used in Hicexp
# objects. X and Y become 23 and 24, unless XY = FALSE or the names include these
# numbers, i.e., the genome has more autosomes. Other names become NA.
.chr_number <- function(chr, XY = TRUE) {
  chr <- sub("^CHR", "", toupper(chr))
  if (XY) {
    if (!"23" %in% chr) chr[chr == "X"] <- "23"
    if (!"24" %in% chr) chr[chr == "Y"] <- "24"
  }
  chr[!grepl("^[0-9]+$", chr)] <- NA
  as.numeric(chr)
}

# Count how many regions of a GRanges object overlap each genomic bin. chr is the
# chromosome number of the bins, 23 and 24 are X and Y unless there are higher
# numbers
.count_overlaps <- function(chr, start, end, regions) {
  regions <- data.frame(chr = as.character(GenomicRanges::seqnames(regions)),
                        start = GenomicRanges::start(regions), 
                        end = GenomicRanges::end(regions))
  regions$chr <- .chr_number(regions$chr, XY = max(chr) <= 24)
  regions <- regions[regions$chr %in% chr, ]
  if (nrow(regions) == 0) {
    return(numeric(length(chr)))
  }
  GenomicRanges::countOverlaps(
    GenomicRanges::makeGRangesFromDataFrame(data.frame(chr, start, end)),
    GenomicRanges::makeGRangesFromDataFrame(regions))
}

# Filter the results of a comparison. If several coefficients or contrasts were
# tested together, at least one logFC should pass the cutoff
.filter_results <- function(hicexp, logfc_cutoff, logcpm_cutoff, p.adj_cutoff, 
                            D_cutoff) {
  res <- results(hicexp)
  if (nrow(res) < 1) {
    stop("Differences must be detected first, see ?hic_exactTest and ?hic_glm")
  }
  logFC <- as.matrix(res[, .logFC_names(res), with = FALSE])
  keep <- rowSums(abs(logFC) >= logfc_cutoff) > 0 & res$logCPM >= logcpm_cutoff & 
    res$p.adj <= p.adj_cutoff & res$D >= D_cutoff
  res[which(keep), ]
}

# Names of the logFC columns, one for each tested coefficient or contrast
.logFC_names <- function(res) {
  grep("^logFC", names(res), value = TRUE)
}

# Table with one row for each region of each interaction. An interaction of a
# region with itself is included once
.split_regions <- function(res) {
  off_diagonal <- res$region1 != res$region2
  regions <- rbind(res, res[off_diagonal, ])
  regions$start <- c(res$region1, res$region2[off_diagonal])
  regions
}

# Combine p-values of one region. 0 in max() and 1 in min() are the limits of
# p-values, they are needed only if there are no p-values
.combine_pvals <- function(p, method) {
  p <- switch(method,
              max = max(p, 0),
              # -2 * sum(log(p)) has a chi-squared distribution with 2n df
              fisher = stats::pchisq(-2 * sum(log(p)), df = 2 * length(p), 
                                     lower.tail = FALSE),
              # 1 - (1 - min(p))^n, accurate for small p-values
              sidak = -expm1(length(p) * log1p(-min(p, 1))))
  .nonzero(p)
}

# Replace zero p-values by the smallest positive number, log10(0) is infinite
.nonzero <- function(p) {
  pmax(p, .Machine$double.xmin)
}
