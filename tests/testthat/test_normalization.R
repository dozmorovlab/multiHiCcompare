test_that('cyclic_loess works', {
  data("hicexp2")
  hicexp_new <- cyclic_loess(hicexp2, 
                             span = 0.5, verbose = FALSE)
  expect_equal(hicexp_new@normalized, TRUE)
  
  # test for errors on wrong input
  expect_error(cyclic_loess(hicexp_new), 
               "Data has already been normalized.")
  data('hicexp2')
  expect_error(cyclic_loess(hicexp2, span = 0),
               "span must be set to NA or a value between 0 and 1")
  expect_error(cyclic_loess(hicexp2, span = 2), 
               "span must be set to NA or a value between 0 and 1")
})


test_that('fastlo works', {
  data("hicexp2")
  hicexp_new <- fastlo(hicexp2, verbose = FALSE)
  expect_equal(hicexp_new@normalized, TRUE)
  
  # test for errors on wrong input
  expect_error(fastlo(hicexp_new),
               "Data has already been normalized.")
  data('hicexp2')
  expect_error(fastlo(hicexp2, span = 0), 
               "span must be set to NA or a value between 0 and 1")
  expect_error(fastlo(hicexp2, span = 2), 
               "span must be set to NA or a value between 0 and 1") 
})


test_that("hic_scale works", {
  h <- sim_hicexp(chr = c(21, 22))
  # no interactions in one sample on chromosome 21, one interaction on chromosome 1
  tab <- hic_table(h)
  tab[chr == 21, IF2 := 0]
  tab <- rbind(data.table::data.table(chr = 1, region1 = 3e7, region2 = 3e7, D = 0, 
                                      IF1 = 10, IF2 = 20, IF3 = 30, IF4 = 40), tab)
  slot(h, "hic_table") <- tab
  scaled <- hic_table(hic_scale(h))
  expect_equal(names(scaled), names(tab))
  expect_equal(scaled[, 1:4], tab[, 1:4])
  libs <- scaled[, lapply(.SD, sum), by = chr, .SDcols = paste0("IF", 1:4)]
  original <- tab[, lapply(.SD, sum), by = chr, .SDcols = paste0("IF", 1:4)]
  expect_equal(unlist(libs[1, -1], use.names = FALSE), rep(10, 4))
  smallest <- min(unlist(original[2, c("IF1", "IF3", "IF4")]))
  expect_equal(unlist(libs[2, -1], use.names = FALSE), smallest * c(1, 0, 1, 1))
  expect_equal(unlist(libs[3, -1], use.names = FALSE), 
               rep(min(unlist(original[3, -1])), 4))
})

test_that("small distance pools are combined, except the last one", {
  pool_rows <- function(rows) {
    pools <- lapply(seq_along(rows), function(i) data.table::data.table(D = rep(i - 1, rows[i])))
    unname(vapply(.check_tables(pools), nrow, 1L))
  }
  expect_equal(pool_rows(c(600, 700, 800)), c(600, 700, 800))
  # with the previous pool
  expect_equal(pool_rows(c(600, 499, 800)), c(1099, 800))
  # the first pool, with the next one
  expect_equal(pool_rows(c(100, 200, 300, 800)), c(600, 800))
  # the last pool is kept
  expect_equal(pool_rows(c(600, 700, 50)), c(600, 700, 50))
  expect_equal(pool_rows(50), 50)
})

test_that("progressive pooling works", {
  tab <- data.table::data.table(D = rep(0:19, each = 1000))
  pools <- .get_dist_tables(tab, max.pool = 0.7)
  distances <- unname(lapply(pools, function(x) unique(x$D)))
  expect_equal(distances, list(0, 1:2, 3:5, 6:9, 10:19))
})
