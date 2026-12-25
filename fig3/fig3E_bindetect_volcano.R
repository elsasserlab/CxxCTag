#!/usr/bin/env Rscript
# Figure 3E: TOBIAS BINDetect differential footprinting, 4d -LIF/-2i vs mESC
# CxxC-CnT (JASPAR mouse ChIP-seq motif collection). Positive differential
# binding score = stronger footprint after LIF/2i withdrawal.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
suppressPackageStartupMessages(library(ggrepel))

res <- read.delim(D$bindetect_results, check.names = FALSE)
names(res)[10:12] <- c("change", "pvalue", "highlighted")
res$highlighted <- res$highlighted %in% c("True", "TRUE", TRUE)
res$mlog10p <- -log10(pmax(res$pvalue, 1e-300))
res$label <- sub("^_", "", res$output_prefix)
res$direction <- ifelse(res$change > 0, "higher in 4d -LIF/-2i", "higher in mESC")
res$direction[!res$highlighted] <- "n.s."
res$direction <- factor(res$direction, levels = c("higher in mESC", "n.s.", "higher in 4d -LIF/-2i"))
show <- res$label %in% sub("^_", "", TOBIAS_TFS)
print(res[show, c("label", "total_tfbs", "change", "pvalue")])
cat("motifs tested:", nrow(res), " highlighted by TOBIAS:", sum(res$highlighted), "\n")

save_source(res[, c("label", "motif_id", "total_tfbs", "change", "pvalue", "mlog10p", "highlighted", "direction")], "fig3E_volcano")
p <- ggplot(res, aes(change, mlog10p, colour = direction)) +
  geom_point(size = 1.2) +
  geom_text_repel(data = res[show, ], aes(label = label), size = 3, show.legend = FALSE,
                  min.segment.length = 0, box.padding = 0.5) +
  scale_colour_manual(values = c(mypal5[1], "grey30", mypal5[2]), name = NULL) +
  labs(x = "differential binding score (4d -LIF/-2i vs mESC)", y = "-log10 p-value",
       title = "BINDetect: CxxC-CnT footprints") +
  theme_pubr(base_size = 10) + theme(legend.position = "bottom")
save_panel(p, "fig3E_bindetect_volcano", 4.5, 4.5)
