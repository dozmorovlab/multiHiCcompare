test_that('exact test works', {
  data("hicexp_diff", "HCT116_r1", "HCT116_r2", "HCT116_r3", "HCT116_r4")
  hicexp_new <- hic_exactTest(hicexp_diff)
  expect_gt(nrow(hicexp_new@comparison), 1)
  
  # test for errors on wrong input
  hicexp_new <- suppressWarnings(make_hicexp(HCT116_r1, 
                                             HCT116_r2, HCT116_r3,
                                             HCT116_r4, groups = c(1,2,3,3)))
  slot(hicexp_new, "normalized") <- TRUE
  # hicexp_new <- fastlo(hicexp_new, verbose = FALSE)
  expect_error(hic_exactTest(hicexp_new))
  
})


test_that('glm works', {
   data("hicexp2")
  hicexp_new <- fastlo(hicexp2, verbose = FALSE)
  d <- model.matrix(~factor(hicexp_new@metadata$group))
  hicexp_new <- hic_glm(hicexp_new, design = d, coef = 2, 
                        method = "QLFTest")
  expect_gt(nrow(hicexp_new@comparison), 1)
  
  # hicexp_new <- hic_glm(hicexp_new, design = d, coef = 2, 
  #                       method = "LRTest")
  # expect_gt(nrow(hicexp_new@comparison), 1)
  # 
  # hicexp_new <- hic_glm(hicexp_new, design = d, coef = 2, 
  #                       method = "Treat")
  # expect_gt(nrow(hicexp_new@comparison), 1)
  
  # test for errors on wrong input
  expect_error(hic_glm(hicexp_new, design = d, coef = 2,contrast = 1, 
                       method = "QLFTest"), 
               "You must enter a value for contrast or a coef, but not both")
  expect_error(hic_glm(hicexp_new, design = d, coef = NA,contrast = NA,
                       method = "QLFTest"), 
               "You must enter a value for contrast or a coef, but not both")
  
})

test_that("likelihood ratio test uses interaction-specific dispersions", {
  h <- suppressWarnings(fastlo(sim_hicexp(n = 6)))
  d <- model.matrix(~meta(h)$group)
  res <- results(hic_glm(h, design = d, coef = 2, method = "LRTest"))
  # the same analysis of each distance pool
  pools <- .get_dist_tables(hic_table(h), max.pool = 0.7)
  expected <- lapply(pools, function(x) {
    y <- edgeR::DGEList(as.matrix(x[, paste0("IF", 1:6), with = FALSE]))
    y <- edgeR::estimateDisp(y, d)
    y <- edgeR::glmLRT(edgeR::glmFit(y, d), coef = 2)$table
    data.table::data.table(x[, 1:3], p = y$PValue, p.adj = p.adjust(y$PValue, "fdr"))
  })
  expected <- data.table::rbindlist(expected)[order(chr, region1, region2), ]
  expect_equal(res$p.value, expected$p)
  expect_equal(res$p.adj, expected$p.adj)
})

test_that("several coefficients or contrasts are tested together", {
  h <- suppressWarnings(fastlo(sim_hicexp(n = 6, groups = rep(c("a", "b", "c"), 2))))
  d <- model.matrix(~meta(h)$group)
  contrast <- cbind(b = c(0, 1, 0), c = c(0, 0, 1))
  for (method in c("QLFTest", "LRTest")) {
    by_coef <- hic_glm(h, design = d, coef = 2:3, method = method)
    by_contrast <- hic_glm(h, design = d, contrast = contrast, method = method)
    expect_equal(results(by_coef)$p.value, results(by_contrast)$p.value)
  }
  expect_error(hic_glm(h, design = d, coef = 2:3, method = "Treat"), "only one coef")
  expect_error(hic_glm(h, design = d, contrast = contrast, method = "Treat"), "only one coef")
  
  # all logFC are in the results, at least one should pass the cutoff
  res <- results(by_contrast)
  paired <- topDirs(by_contrast, logfc_cutoff = 0.5, logcpm_cutoff = 0, p.adj_cutoff = 1)
  expect_true(all(c("logFC.b", "logFC.c") %in% names(paired)))
  expect_equal(nrow(paired), sum(pmax(abs(res$logFC.b), abs(res$logFC.c)) >= 0.5 & res$D >= 1))
  bed <- topDirs(by_contrast, logfc_cutoff = 0.5, logcpm_cutoff = 0, p.adj_cutoff = 1, 
                 return_df = "bed")
  expect_equal(names(bed), c("chr", "start", "end", "count", "avgD", "avgLogFC.b", 
                             "avgLogFC.c", "avgLogCPM", "avgP.adj"))
  expect_error(MD_composite(by_contrast), "logFC.b, logFC.c")
  expect_error(pval_heatmap(by_contrast), "logFC.b, logFC.c")
})

test_that("positive logFC is higher IF in the second group", {
  tabs <- lapply(1:4, sim_hic)
  higher <- tabs[[1]]$region1 == 3.1e7
  for (i in 3:4) tabs[[i]]$IF[higher] <- tabs[[i]]$IF[higher] * 4
  groups <- rep(c("untreated", "treated"), each = 2)
  logFC <- function(groups) {
    h <- make_hicexp(data_list = tabs, groups = groups, filter = FALSE)
    d <- model.matrix(~group, meta(h))
    exact <- results(suppressWarnings(hic_exactTest(h)))
    glm <- results(suppressWarnings(hic_glm(h, design = d, coef = 2)))
    c(mean(exact$logFC[exact$region1 == 3.1e7]), mean(glm$logFC[glm$region1 == 3.1e7]))
  }
  # treated is the first group alphabetically
  expect_true(all(logFC(groups) < -1))
  expect_true(all(logFC(factor(groups, levels = c("untreated", "treated"))) > 1))
})

test_that("samples without interactions are reported", {
  h <- sim_hicexp(chr = c(1, 24))
  hic_table(h)[chr == 24, IF3 := 0]
  slot(h, "normalized") <- TRUE
  expect_error(hic_exactTest(h), "No interactions in IF3 on chromosome 24")
  expect_error(hic_glm(h, design = model.matrix(~meta(h)$group), coef = 2), 
               "No interactions in IF3 on chromosome 24")
})
