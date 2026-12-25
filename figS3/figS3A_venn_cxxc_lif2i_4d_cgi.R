#!/usr/bin/env Rscript
# Supplementary Figure S3A (mESC, mm39): overlap of CxxC-CnT peaks from LIF/2i
# and 4d -LIF/-2i cells with annotated CpG islands. Circle areas are
# proportional to merged regions; labels give the size of each input set.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_diff_cxxc.R"))

cov <- mesc_diff_cxxc()
sets <- attr(cov, "sets")
cgi <- rtracklayer::import(D$cgi_mm39)
cat("peaks: mESC", length(sets$esc), " 4d -LIF/-2i", length(sets$diff), " CpG islands", length(cgi), "\n")
cat("% mESC peaks overlapping CpG islands:", round(100 * mean(overlapsAny(sets$esc, cgi)), 1), "\n")
cat("% 4d peaks overlapping CpG islands:", round(100 * mean(overlapsAny(sets$diff, cgi)), 1), "\n")

p_a <- plot_euler(list(sets$esc, sets$diff, cgi), names = c("mESC CxxC", "4d -LIF/-2i CxxC", "CpG islands"),
                  fills = c(light[1], light[2], "white"))
save_panel(p_a, "figS3A_venn_cxxc_lif2i_4d_cgi", 4.5, 4.5)
save_source(euler_source(list(sets$esc, sets$diff, cgi), c("mESC CxxC", "4d -LIF/-2i CxxC", "CpG islands")), "figS3A_venn_compartments")
