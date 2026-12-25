#!/usr/bin/env Rscript
# Figure 1F: sequence logo of the MAX motif (JASPAR, ChIP-seq derived) used for
# TOBIAS footprinting of CxxC-CnT reads in HEK293T.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
suppressPackageStartupMessages(library(ggseqlogo))

# Parse the JASPAR-format motif file used for BINDetect and pull out MAX
lines <- readLines(D$hek_motifs)
i <- which(lines == ">MAX")
stopifnot(length(i) == 1)
blk <- lines[(i + 1):(i + 4)]
pfm <- do.call(rbind, lapply(blk, function(l) {
  s <- sub("^[ACGT]\\s*\\[", "", l)
  as.numeric(regmatches(s, gregexpr("[0-9.]+", s))[[1]])
}))
dimnames(pfm) <- list(c("A", "C", "G", "T"), NULL)
cat("MAX motif consensus:", paste(rownames(pfm)[apply(pfm, 2, which.max)], collapse = ""), "\n")

save_source(data.frame(base = rownames(pfm), pfm, check.names = FALSE), "fig1F_max_pfm")
p <- ggseqlogo(pfm, method = "bits") + ggtitle("MAX (JASPAR)")
save_panel(p, "fig1F_MAX_motif_logo", 3.5, 2)
