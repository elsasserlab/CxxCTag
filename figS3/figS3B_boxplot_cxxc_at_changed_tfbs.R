#!/usr/bin/env Rscript
# Supplementary Figure S3B (mESC, mm39): mean CxxC-CnT signal per region in
# LIF/2i and 4d -LIF/-2i at the CxxC peak regions containing a lost
# (Pou5f1::Sox2, Sox2, Esrrb) or gained (Myod1) TOBIAS footprint (the regions
# and motif assignment of Fig. 3G/H); paired two-sided t-test per motif group.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_diff_cxxc.R"))

r <- tobias_tfbs_regions()
cat("regions with changed footprints:", length(r), "\n"); print(table(r$name))
mdf <- melt(data.frame(name = r$name, mESC = r$ESC, `4d -LIF/-2i` = r$DIFF, check.names = FALSE),
            id.vars = "name", variable.name = "condition", value.name = "RPGC")
p_b <- ggboxplot(mdf, "name", "RPGC", fill = "condition", palette = mypal5[1:2], outlier.size = 0.5,
                 xlab = NULL, ylab = "CxxC-CnT (RPGC)") +
  stat_compare_means(aes(group = condition), method = "t.test", paired = TRUE, label = "p.signif")
save_panel(p_b, "figS3B_boxplot_cxxc_at_changed_tfbs", 5, 3.5)
save_source(cbind(as.data.frame(r)[, c("seqnames", "start", "end")], motif = r$name, LIF2i_RPGC = r$ESC, `4d_RPGC` = r$DIFF), "figS3B_boxplot")
tests <- do.call(rbind, lapply(levels(r$name), function(tf) {
  x <- r[r$name == tf]
  tt <- t.test(x$DIFF, x$ESC, paired = TRUE)
  cat(sprintf("%-12s n=%3d  mean mESC=%6.1f  mean 4d=%6.1f  paired t-test p=%.2g\n",
              tf, length(x), mean(x$ESC), mean(x$DIFF), tt$p.value))
  data.frame(motif = tf, n = length(x), mean_LIF2i = mean(x$ESC), mean_4d = mean(x$DIFF), paired_t_p = tt$p.value)
}))
save_source(tests, "figS3B_tests")
