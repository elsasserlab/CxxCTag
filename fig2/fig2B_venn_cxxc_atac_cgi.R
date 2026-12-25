#!/usr/bin/env Rscript
# Figure 2B: overlap of mESC CxxC-CnT peaks, mESC ATAC-seq peaks (GSM4766183)
# and CpG islands (mm39).
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_peak_universe.R"))

u <- mesc_peak_universe()
sets <- attr(u, "sets")
cat("peaks: CxxC", length(sets$cxxc), " ATAC", length(sets$atac), " CGI", length(sets$cgi), "\n")
print(table(u$source))
print(table(u$grp))

p <- plot_euler(sets[c("cxxc", "atac", "cgi")], names = c("mESC CxxC", "mESC ATAC", "CpG islands"),
                fills = c(light[2], "grey85", light[1]))
save_panel(p, "fig2B_venn_cxxc_atac_cgi", 4.5, 4.5)
save_source(euler_source(sets[c("cxxc", "atac", "cgi")], c("mESC CxxC", "mESC ATAC", "CpG islands")), "fig2B_venn_compartments")

cat("% CxxC peaks overlapping ATAC peaks:", round(100 * mean(overlapsAny(sets$cxxc, sets$atac)), 1), "\n")
cat("% CxxC peaks overlapping CGI:", round(100 * mean(overlapsAny(sets$cxxc, sets$cgi)), 1), "\n")
cat("% ATAC peaks overlapping CxxC peaks:", round(100 * mean(overlapsAny(sets$atac, sets$cxxc)), 1), "\n")
cat("% CGI overlapping CxxC peaks:", round(100 * mean(overlapsAny(sets$cgi, sets$cxxc)), 1), "\n")
cat("% CGI overlapping ATAC peaks:", round(100 * mean(overlapsAny(sets$cgi, sets$atac)), 1), "\n")
write.table(as.data.frame(u), file.path(OUT, "fig2_peak_union_signal.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
