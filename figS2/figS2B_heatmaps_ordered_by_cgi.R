#!/usr/bin/env Rscript
# Supplementary Figure S2B (mESC): same 10,000 sampled regions as Fig. 2C/D, but
# split by CpG-island overlap (CpG islands on top) and sorted by CxxC + ATAC
# signal within each block.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_peak_universe.R"))

u <- mesc_peak_universe()
s <- sample_loci(u, 10000, seed = 1)
ord <- order(s$cgi * 10000 + s$CxxC + s$ATAC)
cat("CpG-island regions in sample:", sum(s$cgi), "of", length(s), "\n")

hm <- function(bw, ...) plot_bw_heatmap(bw, s, order_by = ord, mode = "center",
                                        max_rows_allowed = 200, verbose = FALSE, ...) + labs(x = NULL)
hs <- list(hm(D$esc_cxxc_bw) + ggtitle("CxxC-CnT"),
           hm(D$esc_atac_bw) + ggtitle("ATAC-seq"),
           hm(D$esc_k27ac_bw) + ggtitle("H3K27ac"),
           hm(D$esc_k4me3_bw) + ggtitle("H3K4me3"),
           hm(D$esc_kdm2a_bw) + ggtitle("KDM2A"),
           hm(D$cpg_density_mm39, zmin = 0.015, zmax = 0.1) + ggtitle("CpG density"))
save_source(do.call(rbind, Map(heatmap_source, hs, c("CxxC-CnT", "ATAC-seq", "H3K27ac", "H3K4me3", "KDM2A", "CpG density"))),
            "figS2B_heatmaps")
save_source(data.frame(row_from_bottom = seq_along(ord), as.data.frame(s)[ord, c("seqnames", "start", "end", "grp", "cgi")]),
            "figS2B_row_order")
save_panel(ggarrange(plotlist = hs, ncol = 6), "figS2B_heatmaps_ordered_by_cgi", 18, 5)
