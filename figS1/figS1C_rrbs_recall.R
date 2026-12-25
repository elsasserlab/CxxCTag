#!/usr/bin/env Rscript
# Supplementary Figure S1C (HEK293T, hg38): recall of the external HEK293 RRBS
# reference classes by the CUT&Tag enrichment classes of Fig. 1C, and CxxC /
# MBD2 / ATAC signal distributions in the recalled vs not-recalled islands.
#
# Reference classes use the same coverage-weighted island RRBS annotation as
# Fig. 1C: unmethylated < 30 %, methylated > 70 %; mixed (30-70 %) and
# no-RRBS-data islands are excluded. An unmethylated island is recalled only if
# CxxC-dominant, a methylated island only if MBD-dominant; all other classes
# (opposite-dominant, dual-enriched, undetected) count as not recalled.
# Denominators include all islands of a reference class. Recall measures
# agreement with the external reference, not validation of methylation calls.
#
# Signals are mean coverage over the full island, log2(signal + 1): CxxC is the
# mean of the two low-salt libraries (RPGC), MBD2 the single library (RPGC),
# ATAC the mean of the two genome-mean-1 4DN HEK293 read-coverage tracks
# (pipeline/4DN_ATAC_provenance.md). Islands on chromosomes absent from a
# bigWig are omitted from that signal distribution, not from the recall.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/hek293_cgi_annotation.R"))
source(P("R/hek293_rrbs_annotation.R"))

cgi <- hek293_cgi_annotation()
signal <- as.data.frame(mcols(cgi))
mcols(cgi) <- mcols(cgi)["type"]
rr <- hek293_rrbs_annotation(cgi)

# Per-island mean of each 4DN ATAC replicate track (overlap-length weighted),
# then the arithmetic replicate mean.
atac_by_rep <- lapply(D$hek_atac_cov_bw, function(atac_file) {
  available <- seqlevels(seqinfo(BigWigFile(atac_file)))
  present <- as.character(seqnames(cgi)) %in% available
  atac_mean <- rep(NA_real_, length(cgi))
  query <- cgi[present]
  g <- rtracklayer::import(atac_file, which = reduce(query))
  hits <- findOverlaps(query, g, ignore.strand = TRUE)
  weights <- width(pintersect(query[queryHits(hits)], g[subjectHits(hits)], ignore.strand = TRUE))
  totals <- tapply(weights * g$score[subjectHits(hits)], queryHits(hits), sum)
  v <- numeric(length(query)); v[as.integer(names(totals))] <- totals
  atac_mean[present] <- v / width(query)
  atac_mean
})
atac_mean <- rowMeans(do.call(cbind, atac_by_rep), na.rm = TRUE)

dat <- cbind(as.data.frame(cgi)[, c("seqnames", "start", "end", "type")], rr,
             CxxC = signal$CxxC, MBD2 = signal$MBD, ATAC = atac_mean)
dat$ATAC_rep1 <- atac_by_rep[[1]]
dat$ATAC_rep2 <- atac_by_rep[[2]]
dat$truth <- ifelse(dat$rrbs_methylation_pct < 30, "unmethylated",
                    ifelse(dat$rrbs_methylation_pct > 70, "methylated", NA_character_))
dat <- dat[!is.na(dat$truth), ]  # exclude RRBS mixed and no-data islands
dat$recalled <- (dat$truth == "unmethylated" & dat$type == "CxxC-dominant") |
                (dat$truth == "methylated" & dat$type == "MBD-dominant")
dat$status <- factor(ifelse(dat$recalled, "recalled", "not recalled"), levels = c("recalled", "not recalled"))
dat$truth <- factor(dat$truth, levels = c("unmethylated", "methylated"))
dat$group <- factor(paste(dat$truth, dat$status, sep = ": "),
                    levels = c("unmethylated: recalled", "unmethylated: not recalled",
                               "methylated: recalled", "methylated: not recalled"))
summary <- as.data.frame(table(truth = dat$truth, status = dat$status))
summary$percent <- 100 * summary$Freq / ave(summary$Freq, summary$truth, FUN = sum)
write.table(summary, file.path(OUT, "figS1C_recall_percentages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(dat, file.path(OUT, "figS1C_recall_island_annotations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summary)
save_source(summary, "figS1C_recall")
save_source(dat[, c("seqnames", "start", "end", "type", "rrbs_methylation_pct", "truth", "status", "group", "CxxC", "MBD2", "ATAC")], "figS1C_signal")

recall <- ggplot(summary, aes(truth, percent, fill = status)) +
  geom_col(position = "stack", width = 0.65) +
  geom_text(aes(label = sprintf("%s\n%.1f%% (n=%s)", status, percent, format(Freq, big.mark = ","))),
            position = position_stack(vjust = 0.5), size = 3) +
  scale_fill_manual(values = c(recalled = "#7DBA9C", `not recalled` = "grey80"), guide = "none") +
  labs(x = "RRBS reference class", y = "CpG islands (%)", title = "CnT label recall") +
  theme_pubr(base_size = 10)
palette <- setNames(c("#00619D", "#7FB0CE", "#A82A34", "#E2A0A6"), levels(dat$group))
labels <- c("unmeth.\nrecalled", "unmeth.\nnot recalled", "meth.\nrecalled", "meth.\nnot recalled")
plots <- lapply(c("CxxC", "MBD2", "ATAC"), function(assay) {
  dd <- dat; dd$value <- log2(dd[[assay]] + 1)
  ggplot(dd, aes(group, value, fill = group)) +
    geom_violin(scale = "width", linewidth = 0.25, na.rm = TRUE) +
    geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.25, na.rm = TRUE) +
    scale_fill_manual(values = palette, guide = "none") +
    scale_x_discrete(labels = labels) +
    labs(x = NULL, y = paste0("log2(", ifelse(assay == "ATAC", "genome-mean-1 coverage", "RPGC"), " + 1)"),
         title = switch(assay, CxxC = "CxxC-CnT (low-salt mean)", MBD2 = "MBD2-CnT", ATAC = "ATAC HEK293 4DN (replicate mean)")) +
    theme_pubr(base_size = 10) + theme(axis.text.x = element_text(size = 8))
})
save_panel(ggarrange(plotlist = c(list(recall), plots), ncol = 4), "figS1C_recall_vs_rrbs", 16, 4.3)
medians <- aggregate(dat[, c("CxxC", "MBD2", "ATAC")], list(group = dat$group), median, na.rm = TRUE)
write.table(medians, file.path(OUT, "figS1C_recall_signal_medians.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(medians)
