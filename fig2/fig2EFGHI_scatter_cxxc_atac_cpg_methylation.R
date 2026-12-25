#!/usr/bin/env Rscript
# Figure 2E-I: per-region signal relationships over the union of mESC CxxC-CnT
# peaks, ATAC-seq peaks and CpG islands, coloured by CpG-island overlap.
# Also prints the Spearman correlations quoted in the text and the partial
# Spearman correlation of CpG density and CxxC-CnT controlling for ATAC-seq.
#   2E: CxxC vs ATAC          2F: CpG density vs CxxC   2G: CpG density vs ATAC
#   2H: CpG methylation (BS-seq) vs CxxC                2I: CpG methylation vs ATAC
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_peak_universe.R"))

u <- mesc_peak_universe()
df <- data.frame(cxxc = u$CxxC, atac = u$ATAC, cg = u$CG, cpgm = u$me,
                 cgi = factor(ifelse(u$cgi, "CpG island", "other"), levels = c("other", "CpG island")))

sc <- function(x, y, xlim, ylim, xlab, ylab) {
  raster(ggscatter(df, x, y, color = "cgi", size = 0.5, alpha = 0.2, palette = mypal5[1:2],
                   xlab = xlab, ylab = ylab) +
           scale_x_continuous(limits = xlim) + scale_y_continuous(limits = ylim) +
           guides(color = guide_legend(override.aes = list(alpha = 1, size = 2))))
}

p_e <- sc("cxxc", "atac", c(0, 300), c(0, 100), "CxxC-CnT (RPGC)", "ATAC-seq")
p_f <- sc("cg", "cxxc", c(0, 0.2), c(0, 300), "CpG density (CpG/bp)", "CxxC-CnT (RPGC)")
p_g <- sc("cg", "atac", c(0, 0.2), c(0, 100), "CpG density (CpG/bp)", "ATAC-seq")
p_h <- sc("cpgm", "cxxc", c(0, 1), c(0, 300), "CpG methylation (BS-seq)", "CxxC-CnT (RPGC)")
p_i <- sc("cpgm", "atac", c(0, 1), c(0, 100), "CpG methylation (BS-seq)", "ATAC-seq")

save_source(cbind(as.data.frame(u)[, c("seqnames", "start", "end", "source")],
                  setNames(df, c("CxxC_RPGC", "ATAC", "CpG_density", "CpG_methylation", "CpG_island"))), "fig2EFGHI_scatter")
save_panel(ggarrange(p_e, p_f, p_g, ncol = 3, common.legend = TRUE), "fig2EFG_scatter_cxxc_atac_cpgdensity", 11, 3.5)
save_panel(ggarrange(p_h, p_i, ncol = 2, common.legend = TRUE), "fig2HI_scatter_cxxc_atac_methylation", 7.5, 3.5)

# correlations quoted in the text
cor_rows <- list()
cors <- function(a, b, sub, lab) {
  ok <- complete.cases(df[, c(a, b)]) & sub
  rho <- cor(df[[a]][ok], df[[b]][ok], method = "spearman")
  cat(sprintf("%-40s n=%6d  Spearman rho = %6.3f\n", lab, sum(ok), rho))
  cor_rows[[length(cor_rows) + 1]] <<- data.frame(comparison = lab, n = sum(ok), spearman_rho = rho)
}
cors("cxxc", "atac", rep(TRUE, nrow(df)), "CxxC vs ATAC, all regions")
cors("cxxc", "atac", df$cgi == "CpG island", "CxxC vs ATAC, CpG islands")
cors("cxxc", "atac", df$cgi == "other", "CxxC vs ATAC, outside CpG islands")
cors("cg", "cxxc", rep(TRUE, nrow(df)), "CpG density vs CxxC")
cors("cg", "atac", rep(TRUE, nrow(df)), "CpG density vs ATAC")
cors("cpgm", "cxxc", rep(TRUE, nrow(df)), "CpG methylation vs CxxC")
cors("cpgm", "atac", rep(TRUE, nrow(df)), "CpG methylation vs ATAC")

# partial Spearman correlation CpG density ~ CxxC | ATAC, from the three pairwise coefficients
ok <- complete.cases(df[, c("cg", "cxxc", "atac")])
r <- cor(df[ok, c("cg", "cxxc", "atac")], method = "spearman")
partial <- (r["cg", "cxxc"] - r["cg", "atac"] * r["cxxc", "atac"]) /
  sqrt((1 - r["cg", "atac"]^2) * (1 - r["cxxc", "atac"]^2))
cat(sprintf("%-40s n=%6d  partial Spearman rho = %6.3f\n", "CpG density vs CxxC | ATAC", sum(ok), partial))
cor_rows[[length(cor_rows) + 1]] <- data.frame(comparison = "CpG density vs CxxC | ATAC (partial)", n = sum(ok), spearman_rho = partial)
save_source(do.call(rbind, cor_rows), "fig2EFGHI_correlations")
