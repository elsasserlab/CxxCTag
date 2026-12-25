#!/usr/bin/env Rscript
# Figure 3C/3D: CxxC-CnT signal in mESC (LIF/2i) vs 4d -LIF/-2i over the union of peaks.
#   3C: scatter of mean RPGC per peak
#   3D: MA plot (log2 fold change vs mean signal); regions with
#       |log2FC| x baseMean > 100 are flagged as up / down.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_diff_cxxc.R"))

cov <- mesc_diff_cxxc()
df <- as.data.frame(cov)
print(table(df$trend))
cat("Spearman rho mESC vs 4d:", round(cor(df$ESC, df$DIFF, method = "spearman"), 3), "\n")
cat("median log2FC:", round(median(df$lfc), 3), "  IQR:", round(IQR(df$lfc), 3), "\n")

pal <- c(down = mypal5[1], none = "grey75", up = mypal5[2])
p_c <- raster(ggscatter(df, "ESC", "DIFF", color = "trend", size = 0.5, alpha = 0.3, palette = pal,
                        xlab = "mESC CxxC-CnT (RPGC)", ylab = "4d -LIF/-2i CxxC-CnT (RPGC)") +
                scale_x_continuous(limits = c(0, 500)) + scale_y_continuous(limits = c(0, 500)) +
                geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
                guides(color = guide_legend(override.aes = list(alpha = 1, size = 2))))
p_d <- raster(ggscatter(df, "baseMean", "lfc", color = "trend", size = 0.5, alpha = 0.3, palette = pal,
                        xlab = "mean CxxC-CnT (RPGC)", ylab = "log2 FC (4d -LIF/-2i / mESC)") +
                scale_x_continuous(limits = c(0, 500)) + scale_y_continuous(limits = c(-10, 10)) +
                geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
                guides(color = guide_legend(override.aes = list(alpha = 1, size = 2))))

save_source(df[, c("seqnames", "start", "end", "source", "ESC", "DIFF", "baseMean", "lfc", "trend")], "fig3CD_scatter_MA")
save_panel(ggarrange(p_c, p_d, ncol = 2, common.legend = TRUE), "fig3CD_scatter_MA_cxxc_lif2i_vs_4d", 7.5, 3.8)
# peak sets with increased / decreased signal (also shown in the Fig. 3A IGV session)
rtracklayer::export.bed(cov[cov$trend == "down"], file.path(OUT, "CxxC_peaks_down_in_4d.bed"))
rtracklayer::export.bed(cov[cov$trend == "up"],   file.path(OUT, "CxxC_peaks_up_in_4d.bed"))
