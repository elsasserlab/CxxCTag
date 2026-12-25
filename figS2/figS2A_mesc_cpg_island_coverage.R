#!/usr/bin/env Rscript
# Supplementary Figure S2A: fraction of integrated mESC CxxC-CnT and ATAC-seq
# (GSM4766183) coverage within mm39 CpG islands, calculated as in Fig. 1E (left)
# by pipeline/cpg_island_coverage.py --mesc. All primary-chromosome islands;
# integrated coverage, not molecule-count FRiP.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
status <- system2("python3", c(shQuote(P("pipeline/cpg_island_coverage.py")), "--mesc"))
stopifnot(status == 0)
qc <- read.delim(file.path(OUT, "figS2A_coverage_qc.tsv"))
qc$sample <- factor(qc$sample, levels = c("CxxC-CnT", "ATAC"))
stopifnot(nrow(qc) == 2, all(qc$percent_coverage_in_cgi >= 0 & qc$percent_coverage_in_cgi <= 100))
p <- ggplot(qc, aes(sample, percent_coverage_in_cgi, fill = sample)) +
  geom_col(width = 0.68, colour = "grey30", linewidth = 0.2) +
  scale_fill_manual(values = c(`CxxC-CnT` = "#00619D", ATAC = "#333333"), guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Coverage in CpG islands (%)", title = "mESC") +
  theme_pubr(base_size = 10)
save_source(qc[, c("sample", "percent_coverage_in_cgi")], "figS2A_fraction")
save_panel(p, "figS2A_fraction_coverage_in_cgi", 3.5, 4)
