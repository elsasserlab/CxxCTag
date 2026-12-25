# Compact profiles; ribbons are standard errors across loci, not replicates.
TOBIAS_TF_LABELS <- c(Pou5f1Sox2 = "Pou5f1::Sox2", Sox2_1 = "Sox2", Esrrb_1 = "Esrrb", Myod1 = "Myod1")
changed_tfbs_profile <- function(bws, loci, title, ylab, default_na = NA_real_) {
  plot_bw_profile(unname(bws), loci, mode = "center", upstream = 2500,
                  downstream = 2500, bin_size = 100, ignore_strand = FALSE,
                  default_na = default_na, show_error = TRUE,
                  labels = c("LIF/2i", "4d -LIF/-2i"),
                  colors = c("#00619D", "#A82A34"), verbose = FALSE) +
    labs(title = title, x = NULL, y = ylab, caption = NULL) +
    theme(plot.title = element_text(size = 8, hjust = 0.5),
          axis.title = element_text(size = 7), axis.text = element_text(size = 6),
          legend.position = "bottom", legend.title = element_blank(),
          legend.text = element_text(size = 6), legend.key.size = grid::unit(0.25, "cm"),
          legend.margin = margin(0, 0, 0, 0), plot.margin = margin(3, 4, 0, 4))
}
