# Results with an interaction of a region with itself, and p.adj equal to the cutoff
res <- data.frame(chr = 22, 
                  region1 = c(1e5, 1e5, 1e5, 2e5), 
                  region2 = c(1e5, 2e5, 3e5, 3e5), 
                  logFC = c(2, -1, 3, 0.5), logCPM = c(8, 7, 6, 5),
                  p.adj = c(0.001, 0.01, 0.005, 0.5))

test_that("topDirs works", {
  h <- sim_results(res)
  paired <- topDirs(h, D_cutoff = 0)
  expect_equal(names(paired), c("chr1", "start1", "end1", "chr2", "start2", "end2", 
                                "D", "logFC", "logCPM", "p.value", "p.adj"))
  expect_equal(paired$p.adj, c(0.001, 0.01, 0.005))
  expect_equal(paired$end2, c(2e5, 3e5, 4e5) - 1)
  
  # interaction of region 1e5 with itself is counted once, p.adj = cutoff is counted
  bed <- topDirs(h, D_cutoff = 0, return_df = "bed")
  expect_equal(names(bed), c("chr", "start", "end", "count", "avgD", "avgLogFC", 
                             "avgLogCPM", "avgP.adj"))
  expect_equal(bed$start, c(1e5, 2e5, 3e5))
  expect_equal(bed$count, c(3, 1, 1))
  expect_equal(bed$avgD, c(1, 1, 2))
  expect_equal(bed$avgLogFC, c(1.3333, -1, 3))
  expect_equal(bed$avgLogCPM, c(7, 7, 6))
  expect_equal(bed$avgP.adj, c(0.01, 0.01, 0.005))
  
  # nothing is significant
  expect_equal(nrow(topDirs(h, p.adj_cutoff = 1e-5)), 0)
  for (method in c("max", "fisher", "sidak")) {
    expect_silent(empty <- topDirs(h, p.adj_cutoff = 1e-5, return_df = "bed", 
                                   pval_aggregate = method))
    expect_equal(nrow(empty), 0)
    expect_equal(names(empty), names(bed))
  }
  expect_error(plot_pvals(empty), "no regions to plot")
  
  # wrong input
  expect_error(topDirs(h, pval_aggregate = "lancaster"), "should be one of")
  expect_error(topDirs(sim_hicexp()), "Differences must be detected first")
})

test_that("p-values of each region are combined", {
  p <- c(0.01, 0.2, 0.6)
  # metap::sumlog(p)$p
  expect_equal(.combine_pvals(p, "fisher"), 0.0364093957, tolerance = 1e-7)
  expect_equal(.combine_pvals(p, "sidak"), 1 - 0.99^3)
  expect_equal(.combine_pvals(p, "max"), 0.6)
  # one p-value does not change
  for (method in c("fisher", "sidak", "max")) {
    expect_equal(.combine_pvals(0.03, method), 0.03)
    expect_equal(.combine_pvals(c(1, 1), method), 1)
  }
  # small and zero p-values, expect_equal() ignores small absolute differences
  expect_equal(.combine_pvals(c(1e-20, 0.5, 1), "sidak") / 3e-20, 1)
  smallest <- .Machine$double.xmin
  expect_identical(.combine_pvals(c(0, 0.5), "sidak"), smallest)
  expect_identical(.combine_pvals(c(0, 0.5, 1), "fisher"), smallest)
  expect_identical(.combine_pvals(c(0, 0), "fisher"), smallest)
  
  h <- sim_results(res)
  bed <- topDirs(h, D_cutoff = 0, return_df = "bed", pval_aggregate = "fisher")
  expect_equal(bed$avgP.adj[1], signif(.combine_pvals(c(0.001, 0.01, 0.005), "fisher"), 5))
})

test_that("Manhattan plots work", {
  pdf(NULL)
  on.exit(dev.off())
  res2 <- rbind(res, data.frame(chr = 23, region1 = 1e5, region2 = 2e5, logFC = 1, 
                                logCPM = 5, p.adj = 0))
  h <- sim_results(res2)
  man <- function(...) manhattan_hicexp(h, ..., return_df = TRUE)
  
  # 5 interactions of 2 regions, one is an interaction of a region with itself
  standard <- man("standard")
  expect_equal(nrow(standard), 9)
  expect_true(all(standard$P > 0))
  count <- man("count", p.adj_cutoff = 0.01)
  expect_equal(names(count), c("CHR", "BP", "count", "SNP"))
  expect_equal(count$count, c(3, 1, 1, 1, 1))
  fisher <- man("fisher", plot.chr = 22)
  expect_equal(fisher$BP, c(1e5, 2e5, 3e5))
  expect_equal(fisher$P[2], .combine_pvals(c(0.01, 0.5), "fisher"))
  sidak <- man("sidak")
  expect_equal(-log10(sidak$P), -log10(c(1 - 0.999^3, 1 - 0.99^2, 1 - 0.995^2, 
                                         rep(.Machine$double.xmin, 2))))
  expect_error(man("count", plot.chr = 1), "must exist in the data")
  
  bed <- topDirs(h, D_cutoff = 0, return_df = "bed")
  expect_no_error(plot_pvals(bed))
  expect_no_error(plot_counts(bed, plot.chr = 23))
  expect_error(plot_counts(bed, plot.chr = 1), "must exist in the data")
  expect_error(plot_pvals(topDirs(h)), "return_df = 'bed'")
})

test_that("pval_heatmap works", {
  pdf(NULL)
  on.exit(dev.off())
  m <- .pval_matrix(res, 1e5)
  expect_equal(m, rbind(c(3, -2, -log10(0.005)), c(-2, NA, -log10(0.5)), 
                        c(-log10(0.005), -log10(0.5), NA)))
  # not significant p-values are set to 1
  expect_equal(.pval_matrix(res, 1e5, alpha = 0.01), 
               rbind(c(3, 0, -log10(0.005)), c(0, NA, 0), c(-log10(0.005), 0, NA)))
  
  # zero p-values
  res2 <- data.frame(chr = 1, region1 = c(1e5, 1e5, 4e5), region2 = c(2e5, 5e5, 6e5), 
                     logFC = 1:3, logCPM = 5, p.adj = c(0, 0.1, 1))
  m <- .pval_matrix(res2, 1e5)
  expect_equal(dim(m), c(6, 6))
  expect_equal(m[1, 2], -log10(.Machine$double.xmin))
  
  # only the selected chromosome is plotted
  h <- sim_results(rbind(res, res2))
  expect_equal(names(pval_heatmap(h, chr = 22)), "22")
  expect_equal(names(pval_heatmap(h)), c("1", "22"))
  expect_error(pval_heatmap(h, chr = 5), "does not appear")
  # nothing is significant on one of the chromosomes
  expect_no_error(pval_heatmap(h, alpha = 1e-10))
})

test_that("perm_test works", {
  # 50 regions on each chromosome, the first 5 regions of chromosome 22 are DIRs
  tab <- expand.grid(region1 = 1:50 * 1e5, region2 = 1:50 * 1e5, chr = 22:23)
  tab <- tab[tab$region1 < tab$region2, ]
  dir <- tab$chr == 22 & tab$region2 <= 5e5
  h <- sim_results(data.frame(tab, logFC = 2, logCPM = 5, p.adj = ifelse(dir, 1e-20, 1)))
  test <- function(regions, num.perm = 99, ...) {
    set.seed(1)
    suppressMessages(perm_test(h, GenomicRanges::GRanges(regions), num.perm = num.perm, ...))
  }
  # all DIRs overlap the feature, and it does not overlap other regions
  expect_equal(test("chr22:100000-599999"), 0.01)
  expect_equal(test("22:100000-599999", pval_aggregate = "fisher"), 0.01)
  # feature overlaps all regions, permutations have the same number of overlaps
  expect_equal(test(c("chr22:1-10000000", "chrX:1-10000000")), 1)
  # feature overlaps 5 DIRs and 50 regions on chromosome X, 100 regions in total
  p <- test(c("chr22:100000-599999", "chrX:1-10000000"), num.perm = 20000)
  expect_lt(abs(p / phyper(4, 55, 45, 5, lower.tail = FALSE) - 1), 0.1)
  # no DIRs, no overlaps
  expect_equal(test("chr22:1-10000000", p.adj_cutoff = 1e-30), 1)
  expect_equal(test("chr22:3000000-4000000"), 1)
  expect_equal(test("chr5:1-10000000"), 1)
  expect_error(perm_test(h, data.frame(chr = 22)), "must be a GRanges object")
})

test_that("exportJuicebox works", {
  res2 <- data.frame(chr = c(22, 23, 24), region1 = 1e5, region2 = c(2e5, 1e6, 3e7), 
                     logFC = 2, logCPM = 5, p.adj = 1e-5)
  export <- function(res, ...) {
    file <- tempfile()
    on.exit(unlink(file))
    suppressMessages(exportJuicebox(sim_results(res), file_name = file, ...))
    read.delim(file, colClasses = "character")
  }
  tab <- export(res2)
  expect_equal(tab$chr1, c("chr22", "chrX", "chrY"))
  expect_equal(tab$chr2, tab$chr1)
  # Juicebox cannot read 1e+06
  expect_equal(tab$x1, rep("100000", 3))
  expect_equal(tab$y1, c("200000", "1000000", "30000000"))
  expect_equal(tab$y2, c("300000", "1100000", "30100000"))
  expect_equal(export(res2, chrXY = FALSE)$chr1, c("chr22", "chr23", "chr24"))
  # genome with 29 autosomes
  res2$chr[3] <- 29
  expect_equal(export(res2)$chr1, c("chr22", "chr23", "chr29"))
})

test_that("Juicebox annotations for the vignette are correct", {
  file <- system.file("extdata", "rao2017Annotations.txt", package = "multiHiCcompare")
  annotations <- read.delim(file)
  expect_equal(nrow(annotations), 11286)
  expect_setequal(annotations$chr1, paste0("chr", c(1:22, "X")))
  expect_equal(annotations$chr2, annotations$chr1)
  # same format as in exportJuicebox()
  exported <- tempfile()
  on.exit(unlink(exported))
  exportJuicebox(hicexp_diff, file_name = exported)
  expect_equal(readLines(file, 1), readLines(exported, 1))
  expect_equal(sapply(annotations, class), sapply(read.delim(exported), class))
})
