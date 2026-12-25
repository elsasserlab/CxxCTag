#!/usr/bin/env Rscript
# Figure 1H: correlation of the TOBIAS MAX footprint score derived from CxxC-CnT
# (HEK293T, low salt rep2) with MAX ChIP-seq signal (GSM8590390) at MAX motif
# sites within CxxC-CnT peaks (the 1,230 sites of Fig. 1G; signals averaged
# over motif centre +/- 500 bp; sites with both signals > 0 are plotted).
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))

bound   <- rtracklayer::import(D$hek_max_bound)
unbound <- rtracklayer::import(D$hek_max_unbound)
max_motifs <- c(bound, unbound)
cat("MAX motifs in CxxC peaks:", length(max_motifs), " bound:", length(bound),
    " unbound:", length(unbound), "\n")

loci <- resize(max_motifs, width = 1001, fix = "center")
df <- as.data.frame(bw_loci(c(D$hek_max_score_bw, D$hek_max_chip_bw), loci = loci,
                            labels = c("TOBIAS_score", "ChIP"), default_na = 0))
df <- df[df$TOBIAS_score > 0 & df$ChIP > 0, ]
df$lgTOB  <- log2(df$TOBIAS_score)
df$lgChIP <- log2(df$ChIP)
cat("Motif sites with both signals > 0:", nrow(df), "\n")
cat("Pearson r (log2):", round(cor(df$lgTOB, df$lgChIP), 3), "\n")

p <- ggscatter(df, "lgTOB", "lgChIP", add = "reg.line", alpha = 0.2, size = 0.8,
               xlab = "log2 TOBIAS MAX footprint score (motif +/-500 bp mean)",
               ylab = "log2 MAX ChIP-seq (motif +/-500 bp mean)") +
  stat_cor(method = "pearson") + ggtitle("MAX: footprint score vs ChIP-seq")
save_source(df[, c("seqnames", "start", "end", "TOBIAS_score", "ChIP", "lgTOB", "lgChIP")], "fig1H_scatter")
save_panel(raster(p), "fig1H_scatter_max_footprint_vs_chip", 3.5, 3.5)
