test_that('make_hicexp works', {
  data("HCT116_r1", "HCT116_r2", "HCT116_r3", "HCT116_r4", "HCT116_r5","HCT116_r6")
  groups <- c(1, 1, 1, 2, 2, 2)
  covariates <- data.frame(enzyme = c('mobi', 'mboi', 'mboi', 'dpnii',
                                      'dpnii', 'dpnii'), 
                           batch = c(1, 2, 1, 2, 1, 2))
  hicexp_new <- make_hicexp(HCT116_r1, HCT116_r2, HCT116_r3, HCT116_r4, HCT116_r5, HCT116_r6, 
                            groups = groups, covariates = covariates)
  expect_is(hicexp_new, "Hicexp")
  
  # test for errors on wrong input
  expect_error(make_hicexp(HCT116_r2, HCT116_r3, HCT116_r4, HCT116_r5, HCT116_r6, 
                           groups = groups, covariates = covariates),
               "Length of groups must equal the number of Hi-C data objects entered")
  expect_error(make_hicexp(HCT116_r1, HCT116_r2, HCT116_r3, HCT116_r4, HCT116_r5, HCT116_r6, 
                           groups = c(1,1,1,2,2), 
                           covariates = covariates), 
               "Length of groups must equal the number of Hi-C data objects entered")
  
  # providing list or data give same results
  dat <- list(HCT116_r1, HCT116_r2, HCT116_r3, HCT116_r4)
  hicexp1 <- make_hicexp(HCT116_r1, HCT116_r2, HCT116_r3, HCT116_r4, 
                         groups = c(1,1,2,2))
  hicexp2 <- make_hicexp(data_list = dat, groups = c(1,1,2,2))
  expect_equal(hicexp1, hicexp2)
})

test_that("chromosome names are converted to numbers", {
  make <- function(...) make_hicexp(..., groups = c(1, 1, 2, 2), filter = FALSE)
  dat <- lapply(1:4, sim_hic)
  expected <- make(data_list = dat)
  # "chr22", "22", and 22 are the same chromosome
  dat[[1]]$chr <- "chr22"
  dat[[2]]$chr <- "22"
  dat[[3]]$chr <- factor("chr22")
  expect_equal(make(data_list = dat), expected)
  # sex chromosomes
  dat <- lapply(1:4, function(i) rbind(sim_hic(i, "chrX"), sim_hic(i + 4, "chrY")))
  expect_equal(unique(hic_table(make(data_list = dat))$chr), c(23, 24))
  lower <- lapply(dat, function(x) transform(x, chr = tolower(chr)))
  expect_equal(make(data_list = lower), make(data_list = dat))
  # chromosomes that cannot be converted
  dat2 <- lapply(dat, function(x) rbind(x, sim_hic(1, "chr1_random"), sim_hic(1, "chrM")))
  expect_warning(h <- make(data_list = dat2), "Not supported: chr1_random, chrM")
  expect_equal(h, make(data_list = dat))
  expect_error(make(data_list = lapply(1:4, sim_hic, chr = "chr1H")), 
               "Not supported: chr1H")
  # X should not be mixed with chromosome 23
  dat <- lapply(1:4, function(i) rbind(sim_hic(i, "chrX"), sim_hic(i, "chr23")))
  expect_error(make(data_list = dat), "Rename X and Y")
})

test_that("only unique interactions within chromosomes are used", {
  make <- function(...) make_hicexp(..., groups = c(1, 1, 2, 2), filter = FALSE)
  dat <- lapply(1:4, sim_hic, bins = 15)
  expected <- make(data_list = dat)
  # lower triangle, both triangles
  lower <- dat
  lower[[2]] <- lower[[2]][, c(1, 3, 2, 4)]
  expect_equal(make(data_list = lower), expected)
  both <- lapply(dat, function(x) {
    lower <- setNames(x[x$region1 < x$region2, c(1, 3, 2, 4)], names(x))
    rbind(x, lower)
  })
  expect_equal(make(data_list = both), expected)
  rounded <- lapply(both, function(x) transform(x, IF = IF * (1 + 1e-12 * seq_along(IF))))
  expect_equal(make(data_list = rounded), expected)
  # different IFs in two triangles, interactions entered twice
  both[[1]]$IF[2] <- both[[1]]$IF[2] + 1
  expect_error(make(data_list = both), "several IFs for the same pair")
  expect_error(make(data_list = lapply(dat, function(x) x[c(1, 1:nrow(x)), ])), 
               "several IFs for the same pair")
  # BEDPE with interactions between chromosomes
  bedpe <- lapply(dat, function(x) {
    x <- data.frame(paste0("chr", x$chr), x$region1, x$region1 + 1e5, 
                    paste0("chr", x$chr), x$region2, x$region2 + 1e5, x$IF)
    trans <- x[1:3, ]
    trans[, 4] <- "chr1"
    rbind(x, trans)
  })
  expect_warning(h <- make(data_list = bedpe), "Removed 12 interactions between")
  expect_equal(h, expected)
})

test_that("input data are checked and not modified", {
  make <- function(...) make_hicexp(..., groups = c(1, 1, 2, 2), filter = FALSE)
  dat <- lapply(1:4, function(i) data.table::as.data.table(sim_hic(i, "chrX")))
  original <- lapply(dat, data.table::copy)
  h <- make(data_list = dat)
  expect_equal(dat, original)
  expect_equal(resolution(h), 1e5)
  expect_equal(range(hic_table(h)$D), c(0, 39))
  
  expect_error(make(dat[[1]]), "at least two")
  expect_error(make(data_list = c(dat[1:3], list(dat[[4]][, 1:3]))), "4 column")
  expect_error(make(data_list = c(dat[1:3], list(as.list(dat[[4]])))), "4 column")
  # different resolutions and positions of bins
  dat[[4]] <- sim_hic(4, "chrX", resolution = 5e5)
  expect_error(make(data_list = dat), "Detected resolutions: 100000, 100000, 100000, 500000")
  dat[[4]] <- original[[4]]
  dat[[4]]$region1 <- dat[[4]]$region1 + 1
  dat[[4]]$region2 <- dat[[4]]$region2 + 1
  expect_error(make(data_list = dat), "positions of genomic bins")
  # a few distant regions in one of the datasets are not a different resolution
  dat[[4]] <- original[[4]][region1 %in% c(3.02e7, 3.04e7) & region2 == 3.08e7, ]
  expect_equal(resolution(make(data_list = dat)), 1e5)
})

test_that("hic_filter works", {
  dat <- lapply(1:4, function(i) rbind(sim_hic(i, 1), sim_hic(i + 4, "X")))
  h <- make_hicexp(data_list = dat, groups = c(1, 1, 2, 2), filter = FALSE)
  # chromosome names with or without "chr", X is chromosome 23
  regions <- GenomicRanges::GRanges(c("chr1:30500000-30600000", "chrX:31000000-31000001"))
  h1 <- suppressMessages(hic_filter(h, remove.regions = regions))
  tab <- hic_table(h1)
  expect_false(any(c(tab$region1, tab$region2)[rep(tab$chr, 2) == 1] %in% c(3.05e7, 3.06e7)))
  expect_false(any(c(tab$region1, tab$region2)[rep(tab$chr, 2) == 23] == 3.1e7))
  # 40 regions, two are removed on chromosome 1, and one on chromosome X
  expect_equal(nrow(tab), 38 * 39 / 2 + 39 * 40 / 2)
  regions <- GenomicRanges::GRanges(c("1:30500000-30600000", "X:31000000-31000001"))
  expect_message(h2 <- hic_filter(h, remove.regions = regions), 
                 "Removed 119 of 1640 interactions overlapping remove.regions")
  expect_equal(h1, h2)
  # default regions are on hg19
  expect_message(hic_filter(h), "not on hg19")
  expect_silent(hic_filter(h, remove.regions = NULL))
  
  # thresholds for zeros and average IF
  slot(h, "hic_table") <- hic_table(h)[1:4, ]
  IFs <- rbind(c(0, 0, 0, 40), c(0, 0, 20, 20), c(5, 5, 5, 5), c(5, 5, 5, 6))
  data.table::set(h@hic_table, NULL, paste0("IF", 1:4), data.table::as.data.table(IFs))
  kept <- function(...) hic_table(hic_filter(h, ..., remove.regions = NULL))$IF4
  expect_equal(kept(zero.p = 0.5, A.min = 5), c(20, 6))
  expect_equal(kept(zero.p = 1, A.min = 0), c(40, 20, 5, 6))
  expect_warning(kept(A.min = 100), "No interactions left")
})
