#!/usr/bin/env Rscript
# Figure 2C/2D: heatmaps (centre +/- 2.5 kb) over a random sample of 10,000
# regions from the union of mESC CxxC-CnT peaks, ATAC-seq peaks and CpG islands,
# grouped into CxxC-only / both / ATAC-only (top to bottom) and sorted by signal
# within group.
#   2C: CxxC-CnT, ATAC-seq (GSM4766183)
#   2D: H3K27ac, H3K4me3, KDM2A CUT&Tag and CpG density
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_peak_universe.R"))

u <- mesc_peak_universe()
s <- sample_loci(u, 10000, seed = 1)
ord <- order(as.numeric(s$grp) * 10000 + s$CxxC + s$ATAC)
cat("sampled loci per group:\n"); print(table(s$grp))

hm <- function(bw, ...) plot_bw_heatmap(bw, s, order_by = ord, mode = "center",
                                        max_rows_allowed = 200, verbose = FALSE, ...) + labs(x = NULL)

h_cxxc <- hm(D$esc_cxxc_bw)  + ggtitle("CxxC-CnT")
h_atac <- hm(D$esc_atac_bw)  + ggtitle("ATAC-seq")
save_source(rbind(heatmap_source(h_cxxc, "CxxC-CnT"), heatmap_source(h_atac, "ATAC-seq")), "fig2C_heatmaps")
p_c <- ggarrange(h_cxxc, h_atac, ncol = 2)
save_panel(p_c, "fig2C_heatmaps_cxxc_atac", 6.5, 5)

h_k27ac <- hm(D$esc_k27ac_bw) + ggtitle("H3K27ac")
h_k4me3 <- hm(D$esc_k4me3_bw) + ggtitle("H3K4me3")
h_kdm2a <- hm(D$esc_kdm2a_bw) + ggtitle("KDM2A")
h_cg    <- hm(D$cpg_density_mm39, zmin = 0.015, zmax = 0.1) + ggtitle("CpG density")
save_source(do.call(rbind, Map(heatmap_source, list(h_k27ac, h_k4me3, h_kdm2a, h_cg),
                               c("H3K27ac", "H3K4me3", "KDM2A", "CpG density"))), "fig2D_heatmaps")
save_source(data.frame(row_from_bottom = seq_along(ord), as.data.frame(s)[ord, c("seqnames", "start", "end", "grp")]),
            "fig2CD_row_order")
p_d <- ggarrange(h_k27ac, h_k4me3, h_kdm2a, h_cg, ncol = 4)
save_panel(p_d, "fig2D_heatmaps_k27ac_k4me3_kdm2a_cpgdensity", 13, 5)
