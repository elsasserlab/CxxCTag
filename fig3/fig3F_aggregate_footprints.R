#!/usr/bin/env Rscript
# Figure 3F: aggregate Tn5-bias-corrected CxxC-CnT signal (TOBIAS ATACorrect)
# around TF binding sites whose footprint is lost (Pou5f1::Sox2, Sox2, Esrrb) or
# gained (Myod1) upon LIF/2i withdrawal; mESC vs 4d -LIF/-2i.
#
# This is an R re-implementation of
#   TOBIAS PlotAggregate --TFBS <sites> --signals <corrected.bw> --flank 60 --smooth 10 --normalize
# (per-base signal, strand-aware, 10-bp running mean, each profile scaled to
# its mean over the flanks so the footprint depth is comparable).
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))

FLANK <- 60; SMOOTH <- 10
signals <- c(mESC = D$esc_cxxc_corrected, `4d -LIF/-2i` = D$diff_cxxc_corrected)

profile <- function(bw, sites) {
  m <- bw_heatmap(bw, loci = sites, mode = "center", bin_size = 1,
                  upstream = FLANK, downstream = FLANK, default_na = 0)[[1]]
  v <- colMeans(m, na.rm = TRUE)
  v <- stats::filter(v, rep(1 / SMOOTH, SMOOTH), sides = 2)
  v <- as.numeric(v)
  flank_idx <- c(seq_len(15), (length(v) - 14):length(v))
  v / mean(v[flank_idx], na.rm = TRUE)
}

rows <- list()
for (tf in names(TOBIAS_TFBS)) {
  sites <- rtracklayer::import(TOBIAS_TFBS[[tf]])
  cat(tf, ":", length(sites), "sites\n")
  for (cond in names(signals)) {
    v <- profile(signals[[cond]], sites)
    rows[[length(rows) + 1]] <- data.frame(tf = tf, condition = cond,
                                           pos = seq(-FLANK, FLANK, length.out = length(v)), signal = v)
  }
}
df <- do.call(rbind, rows)
df$tf <- factor(df$tf, levels = names(TOBIAS_TFBS),
                labels = c("Pou5f1::Sox2 (lost)", "Sox2 (lost)", "Esrrb (lost)", "Myod1 (gained)"))
df$condition <- factor(df$condition, levels = names(signals))

p <- ggplot(df[!is.na(df$signal), ], aes(pos, signal, colour = condition)) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~tf, nrow = 1) +
  scale_colour_manual(values = mypal5[1:2], name = NULL) +
  labs(x = "distance from motif centre (bp)", y = "corrected CxxC-CnT signal (flank-normalised)") +
  theme_pubr(base_size = 10) + theme(legend.position = "bottom")
save_panel(p, "fig3F_aggregate_footprints", 9, 3)
save_source(df, "fig3F_aggregate_profiles")
