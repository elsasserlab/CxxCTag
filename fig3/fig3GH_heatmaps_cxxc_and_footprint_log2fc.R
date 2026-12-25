#!/usr/bin/env Rscript
# Figure 3G/3H: CxxC-CnT peaks that contain a TF binding site with a lost
# (Pou5f1::Sox2, Sox2, Esrrb) or gained (Myod1) TOBIAS footprint, grouped by TF
# and sorted by mESC CxxC signal (same order in all heatmaps; mESC left,
# 4d -LIF/-2i right).
#   3G: CxxC-CnT RPGC signal (centre +/- 2.5 kb) with per-motif average profiles
#   3H: differential TOBIAS footprint scores log2[(4d + 0.01)/(LIF/2i + 0.01)],
#       with overlaid condition profiles above
# Profiles use only the regions assigned to each motif; ribbons are standard
# errors across genomic regions (100-bp bins), not biological replicates.
# Also writes the TOBIAS per-motif score bigWigs (tobias_score_<motif>_<cond>.bw)
# used by Fig. S3C and the Fig. 3A IGV session, and the region BED.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/mesc_diff_cxxc.R"))
source(P("R/changed_tfbs_profiles.R"))

r <- tobias_tfbs_regions()
ord <- attr(r, "order")
cat("CxxC peak regions with changed footprints:", length(r), "\n"); print(table(r$name))
rtracklayer::export.bed(r, file.path(OUT, "fig3GH_regions_with_changed_TFBS.bed"))

hm <- function(bw, ...) plot_bw_heatmap(bw, r, order_by = ord, mode = "center",
                                        max_rows_allowed = 200, verbose = FALSE, ...) + labs(x = NULL)

# 3G ------------------------------------------------------------------------
g1 <- hm(D$esc_cxxc_bw,  zmax = 225) + ggtitle("LIF/2i") + theme(plot.title = element_text(size = 10))
g2 <- hm(D$diff_cxxc_bw, zmax = 225) + ggtitle("4d -LIF/-2i") + theme(plot.title = element_text(size = 10))
g_profiles <- list()
g_values <- list()
for (tf in names(TOBIAS_TFS)) {
  subset <- r[r$name == tf]
  g_profiles[[tf]] <- changed_tfbs_profile(c(D$esc_cxxc_bw, D$diff_cxxc_bw), subset,
                                          TOBIAS_TF_LABELS[[tf]], "RPGC")
  g_values[[tf]] <- transform(g_profiles[[tf]]$data, feature = tf, n_regions = length(subset))
}
g_profile <- ggarrange(plotlist = g_profiles, ncol = 2, nrow = 2)
write.table(do.call(rbind, g_values), file.path(OUT, "fig3G_average_profile_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
save_source(rbind(heatmap_source(g1, "CxxC-CnT LIF/2i"), heatmap_source(g2, "CxxC-CnT 4d -LIF/-2i")), "fig3G_heatmaps")
save_source(do.call(rbind, lapply(names(g_profiles), function(tf) cbind(motif = TOBIAS_TF_LABELS[[tf]], profile_source(g_profiles[[tf]])))),
            "fig3G_profiles")
save_source(data.frame(row_from_bottom = seq_along(ord), as.data.frame(r)[ord, c("seqnames", "start", "end", "name", "ESC", "DIFF")]),
            "fig3GH_row_order")
g_heatmaps <- ggarrange(g1, g2, ncol = 2, common.legend = TRUE)
save_panel(ggarrange(g_profile, g_heatmaps, ncol = 1, heights = c(3, 5)),
           "fig3G_heatmaps_cxxc", 5, 8)

# 3H ------------------------------------------------------------------------
bws <- tobias_score_bigwigs(OUT)
hs <- list()
profile_values <- list()
h_source <- list()
p_source <- list()
for (tf in names(TOBIAS_TFS)) {
  m_diff <- bw_heatmap(bws[[paste0(tf, "_DIFF")]], loci = r, mode = "center", default_na = 0)[[1]]
  m_esc <- bw_heatmap(bws[[paste0(tf, "_ESC")]], loci = r, mode = "center", default_na = 0)[[1]]
  heatmap <- plot_matrix_heatmap(log2((m_diff + 0.01) / (m_esc + 0.01)), ord, zmin = -1, zmax = 1,
                                 title = paste(TOBIAS_TF_LABELS[[tf]], "score log2FC"))
  prof <- changed_tfbs_profile(unlist(bws[paste0(tf, c("_ESC", "_DIFF"))]), r[r$name == tf],
                               TOBIAS_TF_LABELS[[tf]], "Footprint score", default_na = 0)
  profile_values[[tf]] <- transform(prof$data, feature = tf, n_regions = sum(r$name == tf))
  h_source[[tf]] <- matrix_source(log2((m_diff + 0.01) / (m_esc + 0.01)), ord, -1, 1, paste(TOBIAS_TF_LABELS[[tf]], "score log2FC"))
  p_source[[tf]] <- cbind(motif = TOBIAS_TF_LABELS[[tf]], profile_source(prof))
  hs[[tf]] <- ggarrange(prof, heatmap, ncol = 1, heights = c(1.5, 4.5))
}
write.table(do.call(rbind, profile_values), file.path(OUT, "fig3H_average_profile_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
save_source(do.call(rbind, h_source), "fig3H_heatmaps")
save_source(do.call(rbind, p_source), "fig3H_profiles")
save_panel(ggarrange(plotlist = hs, ncol = 4),
           "fig3H_heatmaps_footprint_score_log2fc", 10, 6)

# group boundaries (row index after sorting) for annotation in the layout
cat("rows per TF (top to bottom = last to first in order):\n")
print(rev(table(r$name)))
