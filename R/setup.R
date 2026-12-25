# Shared setup for all figure scripts.
#
# Every figure script starts with the two lines
#   script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
#   source(file.path(script_dir, "..", "R", "setup.R"))
# so it can be run as `Rscript fig1/fig1B_....R` from anywhere, or interactively
# after setwd() into its figure directory.

suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
  library(wigglescout)   # Elsasser lab: https://github.com/cnluzon/wigglescout
  library(bedscout)      # Elsasser lab: https://github.com/cnluzon/bedscout
  library(ggplot2)
  library(ggpubr)
  library(ggrastr)
  library(reshape2)
})

if (!exists("script_dir")) script_dir <- "."
# plots are only written via save_panel(); keep Rscript from opening Rplots.pdf
if (!interactive()) pdf(NULL)
ROOT <- normalizePath(file.path(script_dir, ".."))
P <- function(...) file.path(ROOT, ...)

# Output directory next to the calling script (fig*/output/)
OUT <- file.path(normalizePath(script_dir), "output")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Rasterise point layers of dense scatter plots (keeps PDFs small); uses ragg
# so no Cairo/X11 is required.
raster <- function(p, dpi = 300) ggrastr::rasterise(p, dpi = dpi, dev = "ragg")

save_panel <- function(p, name, width, height) {
  f <- file.path(OUT, paste0(name, ".pdf"))
  ggsave(f, p, width = width, height = height, useDingbats = FALSE)
  message("wrote ", f)
  invisible(f)
}

# ---------------------------------------------------------------------------
# Colours
mypal5 <- c("#00619D", "#A82A34", "orange", "seagreen", "#505050")
light  <- c("#7FB0CE", "#FF2A34", "#FFD55A", "#7DBA9C", "#AFAFAF")
pairs  <- c("#00619D", "#7FB0CE", "#A82A34", "#FF2A34", "orange", "#FFD55A",
            "seagreen", "#7DBA9C", "#505050")

# ---------------------------------------------------------------------------
# Data files (all paths relative to the repository root)
D <- list(
  # HEK293T (hg38). All libraries are untreated cells; "lowsalt" = 150 mM NaCl
  # binding, "highsalt" = 300 mM NaCl; two replicates each (numbered by depth),
  # one MBD-CnT library. TOBIAS footprints were computed on lowsalt_rep2.
  hek_cxxc_low_bw   = P("data/hek293", paste0("HEK293T_CxxC-CnT_lowsalt_rep", 1:2, ".rpgc.bw")),
  hek_cxxc_high_bw  = P("data/hek293", paste0("HEK293T_CxxC-CnT_highsalt_rep", 1:2, ".rpgc.bw")),
  hek_mbd_bw        = P("data/hek293/HEK293T_MBD-CnT_highsalt_rep1.rpgc.bw"),
  hek_cxxc_fp_bw    = P("data/hek293/HEK293T_CxxC-CnT_lowsalt_rep2.rpgc.bw"),
  hek_cxxc_low_pk   = P("data/hek293", paste0("HEK293T_CxxC-CnT_lowsalt_rep", 1:2, "_peaks.narrowPeak")),
  hek_cxxc_high_pk  = P("data/hek293", paste0("HEK293T_CxxC-CnT_highsalt_rep", 1:2, "_peaks.narrowPeak")),
  hek_mbd_pk        = P("data/hek293/HEK293T_MBD-CnT_highsalt_rep1_peaks.narrowPeak"),
  hek_max_bound     = P("data/hek293/tobias/MAX_HEK293T_CxxC-CnT_lowsalt_rep2.footprint_bound.bed"),
  hek_max_unbound   = P("data/hek293/tobias/MAX_HEK293T_CxxC-CnT_lowsalt_rep2.footprint_unbound.bed"),
  hek_max_score_bw  = P("data/hek293/tobias/MAX_HEK293T_CxxC-CnT_lowsalt_rep2.footprint_score.bw"),
  hek_motifs        = P("data/hek293/tobias/JASPAR_Hs_ChIPseq_Motifs.txt"),
  hek_rrbs_meplus   = P("data/external/ENCFF001TMS_HEK293_RRBS.me-plus.hg38.bw"),
  hek_rrbs_meminus  = P("data/external/ENCFF001TMS_HEK293_RRBS.me-minus.hg38.bw"),
  hek_atac_bw       = P("data/external/4DNFIJU9H3YV_HEK293_ATAC.fc.hg38.bw"),
  hek_atac_pk       = P("data/external/4DNFIXKN3IJB_HEK293_ATAC.optimal.hg38.bb"),
  hek_atac_cov_bw   = P("data/external", paste0("4DN_HEK293_ATAC.rep", 1:2, ".mean1.hg38.bw")),
  hek_max_chip_bw   = P("data/external/GSM8590390_THC0720GPZN_MAX_ChIP1_hg38_PE.bw"),
  cgi_hg38          = P("data/genome/CpG_islands.hg38.bed"),
  # mESC (mm39)
  esc_cxxc_bw       = P("data/mesc/mESC_CxxC-CnT.rpgc.bw"),
  diff_cxxc_bw      = P("data/mesc/mESC-4d-LIF2i_CxxC-CnT.rpgc.bw"),
  esc_k27ac_bw      = P("data/mesc/mESC_H3K27ac-CnT.rpgc.bw"),
  esc_k4me3_bw      = P("data/mesc/mESC_H3K4me3-CnT.rpgc.bw"),
  esc_kdm2a_bw      = P("data/mesc/mESC_KDM2A-CnT.rpgc.bw"),
  esc_cxxc_pk       = P("data/mesc/mESC_CxxC-CnT_peaks.narrowPeak"),
  diff_cxxc_pk      = P("data/mesc/mESC-4d-LIF2i_CxxC-CnT_peaks.narrowPeak"),
  esc_k27ac_pk      = P("data/mesc/mESC_H3K27ac-CnT_peaks.narrowPeak"),
  esc_k4me3_pk      = P("data/mesc/mESC_H3K4me3-CnT_peaks.narrowPeak"),
  esc_kdm2a_pk      = P("data/mesc/mESC_KDM2A-CnT_peaks.narrowPeak"),
  esc_atac_bw       = P("data/external/GSM4766183_ESC_ATAC.bs5.mm39.bw"),
  esc_atac_pk       = P("data/external/GSM4766183_ESC_ATAC_peaks.narrowPeak"),
  esc_bsseq_bw      = P("data/external/GSM1127953_DNA_CpG_E14_serum_rep.bedGraph.mm39.bw"),
  cgi_mm39          = P("data/genome/CpG_islands.mm39.bed"),
  cpg_density_mm39  = P("data/genome/CpG_density.100bp.mm39.bw"),
  mm39_chrom_sizes  = P("data/genome/mm39.chrom.sizes"),
  # TOBIAS (mm39)
  esc_cxxc_corrected  = P("data/mesc/tobias/mESC_CxxC-CnT_corrected.bw"),
  diff_cxxc_corrected = P("data/mesc/tobias/mESC-4d-LIF2i_CxxC-CnT_corrected.bw"),
  bindetect_results   = P("data/mesc/tobias/BINDetect_results.txt"),
  tobias_dir          = P("data/mesc/tobias")
)

# All HEK293T libraries (for replicate / salt comparisons in Fig. S1)
HEK_LIBS <- c(`CxxC low salt rep1` = "HEK293T_CxxC-CnT_lowsalt_rep1",
              `CxxC low salt rep2` = "HEK293T_CxxC-CnT_lowsalt_rep2",
              `CxxC high salt rep1` = "HEK293T_CxxC-CnT_highsalt_rep1",
              `CxxC high salt rep2` = "HEK293T_CxxC-CnT_highsalt_rep2",
              `MBD high salt` = "HEK293T_MBD-CnT_highsalt_rep1")
HEK_BW <- setNames(P("data/hek293", paste0(HEK_LIBS, ".rpgc.bw")), names(HEK_LIBS))
HEK_PK <- setNames(P("data/hek293", paste0(HEK_LIBS, "_peaks.narrowPeak")), names(HEK_LIBS))

# Peaks called in both replicates (reproducible peaks): ranges of rep1 that
# overlap a rep2 peak, merged with the overlapping rep2 ranges.
reproducible_peaks <- function(pk_files) {
  a <- read_peaks(pk_files[1]); b <- read_peaks(pk_files[2])
  GenomicRanges::reduce(c(subsetByOverlaps(a, b), subsetByOverlaps(b, a)))
}

# TFs followed up in Fig. 3 (TOBIAS motif names) and their display labels
TOBIAS_TFS <- c(Pou5f1Sox2 = "_Pou5f1Sox2", Sox2_1 = "_Sox2_1",
                Esrrb_1 = "_Esrrb_1", Myod1 = "_Myod1")
TOBIAS_TFBS <- c(Pou5f1Sox2 = P("data/mesc/tobias/TFBS_lost_Pou5f1Sox2.bed"),
                 Sox2_1     = P("data/mesc/tobias/TFBS_lost_Sox2_1.bed"),
                 Esrrb_1    = P("data/mesc/tobias/TFBS_lost_Esrrb_1.bed"),
                 Myod1      = P("data/mesc/tobias/TFBS_gained_Myod1.bed"))

# ---------------------------------------------------------------------------
# Helpers

# Union of several peak sets; each merged range is annotated with the
# comma-separated names of the sets contributing to it.
union_with_source <- function(grl) {
  stopifnot(!is.null(names(grl)))
  for (n in names(grl)) mcols(grl[[n]]) <- DataFrame(source = rep(n, length(grl[[n]])))
  all <- unlist(GRangesList(lapply(grl, function(g) { mcols(g) <- mcols(g)["source"]; g })),
                use.names = FALSE)
  u <- GenomicRanges::reduce(all, with.revmap = TRUE)
  u$source <- vapply(u$revmap, function(i) paste(sort(unique(all$source[i])), collapse = ","), "")
  u$revmap <- NULL
  u
}

# Read a narrowPeak file and (optionally) keep peaks with MACS score > thr
read_peaks <- function(f, min_score = NULL) {
  g <- rtracklayer::import(f)
  if (!is.null(min_score)) g <- g[g$score > min_score]
  g
}

# TOBIAS writes <motif>_all.bed with per-sample footprint scores in trailing
# columns; this converts one score column to a GRanges with a `score` column.
tobias_scores <- function(all_bed, column) {
  df <- read.table(all_bed, sep = "\t", stringsAsFactors = FALSE)
  GRanges(df[[1]], IRanges(df[[2]] + 1, df[[3]]), score = df[[column]], name = df[[4]])
}

# Heatmap of a loci x bins matrix (e.g. from wigglescout::bw_heatmap), rows
# ordered by `ord` (first element at the bottom, as in plot_bw_heatmap), values
# clipped to [zmin, zmax] and shown on a diverging scale.
plot_matrix_heatmap <- function(m, ord, zmin, zmax, title = NULL, legend = "log2FC",
                                low = "#762A83", mid = "grey95", high = "#1B7837") {
  m <- m[ord, , drop = FALSE]
  df <- data.frame(row = rep(seq_len(nrow(m)), ncol(m)),
                   col = rep(seq_len(ncol(m)), each = nrow(m)),
                   value = pmin(pmax(as.vector(m), zmin), zmax))
  ggplot(df, aes(col, row, fill = value)) + geom_raster() +
    scale_fill_gradient2(low = low, mid = mid, high = high, midpoint = 0, limits = c(zmin, zmax), name = legend) +
    scale_x_continuous(breaks = c(1, ceiling(ncol(m) / 2), ncol(m)), labels = c("-2.5kb", "center", "+2.5kb"), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(1, nrow(m)), labels = c(nrow(m), 1), expand = c(0, 0)) +
    geom_vline(xintercept = ceiling(ncol(m) / 2), linetype = 3, linewidth = 0.3) +
    labs(x = NULL, y = paste("GRanges -", nrow(m), "loci"), title = title) +
    theme_classic(base_size = 10) + theme(axis.line = element_blank(), plot.title = element_text(hjust = 0.5))
}

# Sample n loci reproducibly
sample_loci <- function(gr, n, seed = 1) {
  set.seed(seed)
  if (length(gr) <= n) return(gr)
  gr[sort(sample(length(gr), n))]
}

# ---------------------------------------------------------------------------
# Source data: every panel script writes the numbers it draws to
# fig*/output/<panel>.source.tsv; make_source_data.py collects these into
# figures/source_data.xlsx (one sheet per panel).
save_source <- function(df, name) {
  f <- file.path(OUT, paste0(name, ".source.tsv"))
  write.table(as.data.frame(df), f, sep = "\t", quote = FALSE, row.names = FALSE)
  message("wrote ", f)
  invisible(f)
}

# Heatmap values as drawn by plot_bw_heatmap: rows are downsampled to <= 200
# blocks (mean of consecutive loci, block 1 = bottom of the heatmap) and values
# are clipped to the colour limits. One row per block, one column per bin
# (named by bin centre relative to the locus centre).
heatmap_source <- function(p, track, bin_size = 100, upstream = 2500) {
  d <- as.data.frame(p$data)[, c("x", "y", "value")]
  w <- reshape2::dcast(d, y ~ x, value.var = "value")
  pos <- -upstream + (as.integer(names(w)[-1]) - 0.5) * bin_size
  names(w) <- c("row_block_from_bottom", paste0("bin_", pos))
  cbind(track = track, w)
}

# Same for a loci x bins matrix drawn by plot_matrix_heatmap (no downsampling).
matrix_source <- function(m, ord, zmin, zmax, track, bin_size = 100, upstream = 2500) {
  m <- pmin(pmax(m[ord, , drop = FALSE], zmin), zmax)
  pos <- -upstream + (seq_len(ncol(m)) - 0.5) * bin_size
  w <- data.frame(row_from_bottom = seq_len(nrow(m)), m)
  names(w) <- c("row_from_bottom", paste0("bin_", pos))
  cbind(track = track, w)
}

# Average profile as drawn by plot_bw_profile (mean and standard error per bin).
profile_source <- function(p, bin_size = 100, upstream = 2500) {
  d <- as.data.frame(p$data)
  data.frame(sample = d$sample, position = -upstream + (d$index - 0.5) * bin_size,
             mean = d$mean, sderror = d$sderror)
}

# Compartment counts shown in a bedscout::plot_euler diagram.
euler_source <- function(sets, names) {
  fit <- getFromNamespace("fit_euler", "bedscout")(sets, names = names)
  data.frame(compartment = names(fit$original.values), count = as.numeric(fit$original.values))
}
