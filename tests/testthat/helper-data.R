# Simulated Hi-C dataset in the sparse upper triangular format
sim_hic <- function(seed, chr = 22, bins = 40, resolution = 1e5) {
  set.seed(seed)
  tab <- expand.grid(i = seq_len(bins), j = seq_len(bins))
  tab <- tab[tab$i <= tab$j, ]
  data.frame(chr = chr, region1 = 3e7 + tab$i * resolution, 
             region2 = 3e7 + tab$j * resolution,
             IF = rnbinom(nrow(tab), mu = 20 + 300 / (tab$j - tab$i + 1), size = 20))
}

# Simulated Hicexp object, IFs of the second group are not changed
sim_hicexp <- function(chr = 22, n = 4, groups = rep(1:2, each = n / 2)) {
  tabs <- lapply(seq_len(n), function(i) {
    do.call(rbind, lapply(seq_along(chr), function(k) sim_hic(100 * k + i, chr[k])))
  })
  make_hicexp(data_list = tabs, groups = groups, filter = FALSE)
}

# Hicexp object with the specified results of a comparison
sim_results <- function(res, resolution = 1e5) {
  res <- data.table::as.data.table(res)
  res$D <- (res$region2 - res$region1) / resolution
  if (!"p.value" %in% names(res)) res$p.value <- res$p.adj
  first <- c("chr", "region1", "region2", "D")
  data.table::setcolorder(res, c(first, setdiff(names(res), first)))
  new("Hicexp", hic_table = res[, first, with = FALSE], comparison = res,
      metadata = data.frame(group = factor(c(1, 1, 2, 2))), 
      resolution = resolution, normalized = TRUE)
}
