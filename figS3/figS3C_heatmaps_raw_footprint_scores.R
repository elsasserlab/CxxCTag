#!/usr/bin/env Rscript
# Supplementary Figure S3C (mESC, mm39): paired raw TOBIAS footprint-score
# heatmaps (LIF/2i | 4d -LIF/-2i; colour scale capped at 0.1) for Pou5f1::Sox2,
# Sox2, Esrrb and Myod1 over the same 688 regions and row order as Fig. 3G/H,
# with the two condition average profiles (assigned motif subset only; ribbons
# are standard errors across regions) above each heatmap pair. Complements the
# differential (log2FC) heatmaps of Fig. 3H.
# Requires the per-motif score bigWigs written by fig3/fig3GH_*.R (fig3/output/).
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_diff_cxxc.R"))
source(P("R/changed_tfbs_profiles.R"))

r <- tobias_tfbs_regions()
ord <- attr(r, "order")
bws <- tobias_score_bigwigs(file.path(ROOT, "fig3", "output"))
hs <- list()
profile_values <- list()
h_source <- list()
p_source <- list()
for (tf in names(TOBIAS_TFS)) {
  pair <- list()
  for (cond in c("ESC", "DIFF")) {
    pair[[cond]] <- plot_bw_heatmap(bws[[paste(tf, cond, sep = "_")]], r,
                                    order_by = ord, mode = "center", zmax = 0.1,
                                    default_na = 0, max_rows_allowed = 200, verbose = FALSE) +
      labs(x = NULL, fill = "Footprint score") +
      ggtitle(ifelse(cond == "ESC", "LIF/2i", "4d -LIF/-2i")) +
      theme(plot.title = element_text(size = 10))
  }
  prof <- changed_tfbs_profile(unlist(bws[paste0(tf, c("_ESC", "_DIFF"))]), r[r$name == tf],
                               TOBIAS_TF_LABELS[[tf]], "Footprint score", default_na = 0)
  profile_values[[tf]] <- transform(prof$data, feature = tf, n_regions = sum(r$name == tf))
  h_source[[tf]] <- rbind(heatmap_source(pair$ESC, paste(TOBIAS_TF_LABELS[[tf]], "LIF/2i")),
                          heatmap_source(pair$DIFF, paste(TOBIAS_TF_LABELS[[tf]], "4d -LIF/-2i")))
  p_source[[tf]] <- cbind(motif = TOBIAS_TF_LABELS[[tf]], profile_source(prof))
  hs[[tf]] <- ggarrange(prof, ggarrange(plotlist = pair, ncol = 2, common.legend = TRUE),
                        ncol = 1, heights = c(1.5, 4.5))
}
write.table(do.call(rbind, profile_values), file.path(OUT, "figS3C_average_profile_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
save_source(do.call(rbind, h_source), "figS3C_heatmaps")
save_source(do.call(rbind, p_source), "figS3C_profiles")
save_panel(ggarrange(plotlist = hs, ncol = 2, nrow = 2), "figS3C_heatmaps_raw_footprint_scores", 10, 12)
