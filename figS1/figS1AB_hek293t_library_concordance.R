#!/usr/bin/env Rscript
# Supplementary Figure S1A/B (HEK293T, hg38): concordance of the five libraries
# at the CpG islands retained in Fig. 1C.
#   A: pairwise Pearson correlations of log2(mean island signal + 1) between the
#      five libraries (CxxC-CnT 2x low salt, 2x high salt; MBD2-CnT)
#   B: CxxC-CnT signal at CpG islands: low-salt rep1 vs rep2, high-salt rep1 vs
#      rep2, and low salt vs high salt (replicate means)
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/hek293_cgi_annotation.R"))

cgi <- hek293_cgi_annotation()
mcols(cgi) <- NULL

cov <- as.data.frame(mcols(bw_loci(HEK_BW, cgi, labels = names(HEK_BW), default_na = 0)))
names(cov) <- names(HEK_BW)
lg <- log2(cov + 1)

# A ------------------------------------------------------------------------
cm <- cor(lg, method = "pearson")
print(round(cm, 2))
cdf <- melt(cm); names(cdf) <- c("a", "b", "r")
p_a <- ggplot(cdf, aes(a, b, fill = r)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient(low = "white", high = mypal5[2], limits = c(0, 1), name = "Pearson r") +
  labs(x = NULL, y = NULL, title = "log2 signal at CpG islands") +
  theme_pubr(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
save_source(data.frame(library = rownames(cm), round(cm, 4), check.names = FALSE), "figS1A_correlation_matrix")
save_panel(p_a, "figS1A_correlation_matrix_hek293t_libraries", 5, 4.2)

# B ------------------------------------------------------------------------
lg$`CxxC low salt mean`  <- log2(rowMeans(cov[, 1:2]) + 1)
lg$`CxxC high salt mean` <- log2(rowMeans(cov[, 3:4]) + 1)
sc <- function(x, y, title) {
  raster(ggscatter(lg, x, y, size = 0.4, alpha = 0.2, add = "reg.line",
                   xlab = paste("log2", x, "(RPGC+1)"), ylab = paste("log2", y, "(RPGC+1)")) +
           stat_cor(method = "pearson") + ggtitle(title))
}
p_b <- ggarrange(sc("CxxC low salt rep1", "CxxC low salt rep2", "low salt replicates"),
                 sc("CxxC high salt rep1", "CxxC high salt rep2", "high salt replicates"),
                 sc("CxxC low salt mean", "CxxC high salt mean", "low vs high salt"), ncol = 3)
save_source(cbind(as.data.frame(cgi)[, c("seqnames", "start", "end")], lg), "figS1B_scatter")
save_panel(p_b, "figS1B_cxxc_replicates_and_salt_at_cgi", 10.5, 3.6)
