#!/usr/bin/env Rscript
# Figure 1C: CxxC/MBD2 CUT&Tag signal classes at CpG islands (HEK293T, hg38;
# CxxC-CnT = mean of the two low-salt replicates) compared with coverage-weighted
# HEK293 RRBS classes (alluvial plot, left) and MBD-CnT vs CxxC-CnT island signal
# coloured by class (scatter, right). Classes describe enrichment, not methylation.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/hek293_cgi_annotation.R"))
source(P("R/hek293_rrbs_annotation.R"))
suppressPackageStartupMessages(library(ggalluvial))

cgi <- hek293_cgi_annotation()
df <- as.data.frame(mcols(cgi))

p <- ggscatter(df, "MBD", "CxxC", color = "type", size = 0.3, alpha = 0.3,
               palette = c(mypal5[1:3], "grey70"),
               xlab = "MBD-CnT (RPGC)", ylab = "CxxC-CnT (RPGC)") +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 2))) + theme(legend.position = "right")
p <- raster(p)

cat("Spearman rho MBD vs CxxC:", round(cor(df$MBD, df$CxxC, method = "spearman"), 3), "\n")
save_panel(p, "fig1C_scatter_mbd_vs_cxxc", 4.5, 3.5)
save_source(cbind(as.data.frame(cgi)[, c("seqnames", "start", "end")], df[, c("MBD", "CxxC", "type")]), "fig1C_scatter")

rr <- hek293_rrbs_annotation(cgi)
annotation <- cbind(as.data.frame(cgi)[, c("seqnames", "start", "end")], df, rr)
write.table(annotation, file.path(OUT, "fig1C_island_annotations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
counts <- as.data.frame(table(signal_class = cgi$type, rrbs_class = rr$rrbs_class))
counts <- counts[counts$Freq > 0, ]
write.table(counts, file.path(OUT, "fig1C_alluvial_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(counts)
save_source(counts, "fig1C_alluvial")
signal_labels <- c('CxxC-dominant\n("unmethylated")', 'MBD-dominant\n("methylated")',
                   'dual-enriched\n(mixed)', 'undetected')
counts$signal_label <- factor(signal_labels[match(counts$signal_class, levels(cgi$type))], levels = signal_labels)
cols <- setNames(c(mypal5[1:3], "grey70"), signal_labels)
alluvial <- ggplot(counts, aes(axis1 = signal_label, axis2 = rrbs_class, y = Freq)) +
  geom_alluvium(aes(fill = signal_label), width = 0.16, alpha = 0.65) +
  geom_stratum(width = 0.16, fill = "grey95", colour = "grey50") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.6, lineheight = 0.85) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_x_discrete(limits = c("CxxC/MBD signal class", "RRBS methylation"), expand = c(0.25, 0.1)) +
  labs(x = NULL, y = "CpG islands", subtitle = "RRBS: coverage-weighted island methylation") +
  theme_classic(base_size = 10) + theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
                                      plot.subtitle = element_text(size = 9))
save_panel(alluvial, "fig1C_alluvial_signal_vs_rrbs", 6, 4.5)
save_panel(ggarrange(alluvial, p, ncol = 2, widths = c(1.3, 1)), "fig1C_alluvial_and_scatter", 11, 4.5)
