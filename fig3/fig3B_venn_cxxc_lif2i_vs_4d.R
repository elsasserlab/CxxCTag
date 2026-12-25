#!/usr/bin/env Rscript
# Figure 3B: overlap of CxxC-CnT peaks in mESC (LIF/2i) and after 4 d of LIF/2i
# withdrawal. Labels report input peak counts; areas represent merged regions.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_diff_cxxc.R"))

cov <- mesc_diff_cxxc()
sets <- attr(cov, "sets")
cat("peaks: mESC", length(sets$esc), " 4d -LIF/-2i", length(sets$diff), "\n")
print(table(cov$source))
cat("% mESC peaks overlapping 4d peaks:", round(100 * mean(overlapsAny(sets$esc, sets$diff)), 1), "\n")
cat("% 4d peaks overlapping mESC peaks:", round(100 * mean(overlapsAny(sets$diff, sets$esc)), 1), "\n")

p <- plot_euler(sets, names = c("mESC CxxC", "4d -LIF/-2i CxxC"), fills = c(light[1], light[2]))
save_panel(p, "fig3B_venn_cxxc_lif2i_vs_4d", 4, 4)
save_source(euler_source(sets, c("mESC CxxC", "4d -LIF/-2i CxxC")), "fig3B_venn_compartments")
