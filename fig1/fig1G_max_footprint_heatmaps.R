#!/usr/bin/env Rscript
# Figure 1G: MAX motifs within CxxC-CnT peaks (TOBIAS BINDetect on HEK293T
# CxxC-CnT low salt rep2),
# ordered by TOBIAS footprint score. Heatmaps (motif centre +/- 2.5 kb) of
# CxxC-CnT signal, TOBIAS footprint score and MAX ChIP-seq (GSM8590390).
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))

bound   <- rtracklayer::import(D$hek_max_bound)
unbound <- rtracklayer::import(D$hek_max_unbound)
max_motifs <- c(bound, unbound)
cat("MAX motifs in CxxC peaks:", length(max_motifs), " bound:", length(bound),
    " unbound:", length(unbound), "\n")

# order by footprint score in the central 1.4 kb window (bins 20-33 of 51)
rows_score <- bw_heatmap(D$hek_max_score_bw, loci = max_motifs, default_na = 0, mode = "center")[[1]]
ord <- order(rowMeans(rows_score[, 20:33]))

hm <- function(bw, ...) plot_bw_heatmap(bw, max_motifs, order_by = ord, mode = "center",
                                        max_rows_allowed = 200, verbose = FALSE,
                                        default_na = 0, ...) + labs(x = NULL)

h_cxxc1 <- hm(D$hek_cxxc_low_bw[1]) + ggtitle("CxxC-CnT low salt rep1")
h_cxxc2 <- hm(D$hek_cxxc_low_bw[2]) + ggtitle("CxxC-CnT low salt rep2")
h_score <- hm(D$hek_max_score_bw) + ggtitle("MAX footprint score (TOBIAS, rep2)")
h_chip  <- hm(D$hek_max_chip_bw)  + ggtitle("MAX ChIP-seq")

save_source(do.call(rbind, Map(heatmap_source, list(h_cxxc1, h_cxxc2, h_score, h_chip),
                               c("CxxC low salt rep1", "CxxC low salt rep2", "MAX footprint score", "MAX ChIP-seq"))),
            "fig1G_heatmaps")
p <- ggarrange(h_cxxc1, h_cxxc2, h_score, h_chip, ncol = 4)
save_panel(p, "fig1G_heatmaps_max_motifs", 12.5, 5)
