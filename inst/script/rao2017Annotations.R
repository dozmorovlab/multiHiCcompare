# Create inst/extdata/rao2017Annotations.txt, Juicebox annotations of the regions
# differentially interacting between normal and auxin-treated (6 hrs) HCT-116
# cells, 100KB resolution, hg19 (Rao 2017). The original file was exported in 2018
# with exportJuicebox(rao2017, logfc_cutoff = 2, logcpm_cutoff = 1, p.adj_cutoff = 0.001),
# see the juiceboxVisualization vignette. It had chromosome X as chr23, which
# Juicebox does not recognize. Run from the package folder.

original <- "https://raw.githubusercontent.com/jstansfield0/Rao2017Annotations/master/rao2017Annotations.txt"
annotations <- read.delim(original, colClasses = "character")
annotations$chr1 <- sub("^chr23$", "chrX", annotations$chr1)
annotations$chr2 <- sub("^chr23$", "chrX", annotations$chr2)
write.table(annotations, file = "inst/extdata/rao2017Annotations.txt", quote = FALSE,
            sep = "\t", row.names = FALSE, col.names = TRUE)
