#!/usr/bin/env Rscript
# Figure 1E: fraction of integrated coverage within CpG islands (left) and
# island-centred average profiles (right), each track divided by its measured
# genome-wide mean on hg38 chr1-22,X,Y. Exact integrals are computed by
# pipeline/cpg_island_coverage.py (pyBigWig). All annotated primary-chromosome
# islands are used, without any CxxC-dependent selection. CxxC-CnT tracks are
# extended-fragment RPGC coverage; the two 4DN HEK293 ATAC tracks are aligned
# read-mate coverage (see pipeline/4DN_ATAC_provenance.md).
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
status <- system2("python3", shQuote(P("pipeline/cpg_island_coverage.py")))
stopifnot(status == 0)
qc <- read.delim(file.path(OUT, "fig1E_coverage_qc.tsv"))
stopifnot(all(abs(qc$normalized_genome_mean - 1) < 1e-8))
cgi <- rtracklayer::import(D$cgi_hg38)
primary <- c(paste0("chr", 1:22), "chrX", "chrY")
cgi <- GenomeInfoDb::keepSeqlevels(cgi, intersect(primary, seqlevels(cgi)), pruning.mode = "coarse")
qc$condition <- factor(c("CxxC low salt", "CxxC low salt", "CxxC high salt", "CxxC high salt", "ATAC", "ATAC"),
                       levels = c("CxxC low salt", "CxxC high salt", "ATAC"))
cols <- c("#00619D", "#7FB0CE", "#A82A34", "#E2A0A6", "#333333", "#999999")
p_fraction <- ggplot(qc, aes(condition, percent_coverage_in_cgi, fill = sample)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68, colour = "grey30", linewidth = 0.2) +
  scale_fill_manual(values = setNames(cols, qc$sample), guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Coverage in CpG islands (%)") + theme_pubr(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

profiles <- lapply(seq_len(nrow(qc)), function(i) {
  loci <- cgi
  p <- plot_bw_profile(P(qc$file[i]), loci, mode = "center", upstream = 2500, downstream = 2500,
                       bin_size = 100, default_na = 0, ignore_strand = TRUE,
                       labels = qc$sample[i], verbose = FALSE)
  p$data$mean <- p$data$mean * qc$scale_to_mean1[i]
  p$data$sderror <- p$data$sderror * qc$scale_to_mean1[i]
  p
})
p_profile <- profiles[[1]]
p_profile$data <- do.call(rbind, lapply(profiles, function(p) p$data))
write.table(p_profile$data, file.path(OUT, "fig1E_cgi_profile_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p_profile <- p_profile + scale_colour_manual(values = setNames(cols, qc$sample)) +
  scale_fill_manual(values = setNames(cols, qc$sample)) +
  geom_hline(yintercept = 1, linetype = 3, colour = "grey60") +
  labs(x = "Distance from CpG-island centre", y = "Signal / genome-wide mean", caption = NULL) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8),
        axis.title = element_text(size = 10), axis.text = element_text(size = 9),
        plot.margin = margin(10, 8, 5, 12))
save_source(qc[, c("sample", "condition", "percent_coverage_in_cgi")], "fig1E_fraction")
save_source(profile_source(p_profile), "fig1E_profiles")
save_panel(p_fraction, "fig1E_fraction_coverage_in_cgi", 3.5, 4)
save_panel(p_profile, "fig1E_cgi_profiles", 6, 4)
save_panel(ggarrange(p_fraction, p_profile, ncol = 2, widths = c(1, 1.7)), "fig1E_cpg_island_coverage", 10, 4.5)
