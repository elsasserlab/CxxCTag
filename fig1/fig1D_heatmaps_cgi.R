#!/usr/bin/env Rscript
# Figure 1D: heatmaps over all hg38 CpG islands (centre +/- 2.5 kb), ordered by
# the CxxC-minus-MBD signal (islands with both signals high are placed at the
# bottom): MBD-CnT, CxxC-CnT at low (150 mM NaCl) and high (300 mM NaCl) salt
# (both replicates each), ATAC-seq (4DN HEK293), RRBS methylated CpGs (me+) and RRBS
# unmethylated CpGs (me-) from ENCODE. HEK293T, hg38.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/hek293_cgi_annotation.R"))

cgi <- hek293_cgi_annotation()
mcols(cgi) <- NULL

rows_mbd  <- bw_heatmap(D$hek_mbd_bw, loci = cgi, mode = "center")[[1]]
rows_cxxc <- bw_heatmap(D$hek_cxxc_low_bw, loci = cgi, mode = "center")
rows_cxxc <- (rows_cxxc[[1]] + rows_cxxc[[2]]) / 2
me_ratio <- rowMeans(rows_cxxc, na.rm = TRUE) - rowMeans(rows_mbd, na.rm = TRUE)
mixed <- which(rowMeans(rows_cxxc, na.rm = TRUE) > 50 & rowMeans(rows_mbd, na.rm = TRUE) > 50)
me_ratio[mixed] <- me_ratio[mixed] - 10000
ord <- order(me_ratio)

hm <- function(bw, ...) plot_bw_heatmap(bw, cgi, order_by = ord, mode = "center",
                                        max_rows_allowed = 200, verbose = FALSE, ...) + labs(x = NULL)

hs <- list(
  hm(D$hek_mbd_bw, zmax = 150) + ggtitle("MBD-CnT"),
  hm(D$hek_cxxc_low_bw[1],  zmax = 150) + ggtitle("CxxC-CnT low salt rep1"),
  hm(D$hek_cxxc_low_bw[2],  zmax = 150) + ggtitle("CxxC-CnT low salt rep2"),
  hm(D$hek_cxxc_high_bw[1], zmax = 150) + ggtitle("CxxC-CnT high salt rep1"),
  hm(D$hek_cxxc_high_bw[2], zmax = 150) + ggtitle("CxxC-CnT high salt rep2"),
  hm(D$hek_atac_bw, default_na = 0, zmax = 10) + ggtitle("ATAC (4DN)") + labs(fill = "FC"),
  # RRBS tracks are sparse per-CpG values (% methylated / % unmethylated);
  # bins average over 100 bp, so cap the colour scale low to show presence.
  hm(D$hek_rrbs_meplus,  default_na = 0, zmax = 5) + ggtitle("RRBS me+"),
  hm(D$hek_rrbs_meminus, default_na = 0, zmax = 5) + ggtitle("RRBS me-"))

cat("islands with CxxC and MBD2 both > 50 (moved to the bottom):", length(mixed), "of", length(cgi), "\n")
tracks <- c("MBD-CnT", "CxxC low salt rep1", "CxxC low salt rep2", "CxxC high salt rep1", "CxxC high salt rep2",
            "ATAC (4DN, fold change)", "RRBS me+", "RRBS me-")
save_source(do.call(rbind, Map(heatmap_source, hs, tracks)), "fig1D_heatmaps")
save_panel(ggarrange(plotlist = hs, ncol = 8), "fig1D_heatmaps_cgi", 24, 5)
