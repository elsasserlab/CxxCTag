# Shared by the fig3 / figS3 scripts.
#
# mesc_diff_cxxc(): union of CxxC-CnT peaks called in mESC and in 4d -LIF/-2i
# cells, with mean RPGC signal of both conditions, baseMean, log2 fold change
# and a simple "trend" call (up / down / none).
#
# tobias_tfbs_regions(): CxxC peak regions (from the union above) that contain a
# TF binding site whose TOBIAS footprint changed between mESC and 4d -LIF/-2i
# (lost: Pou5f1::Sox2, Sox2, Esrrb; gained: Myod1). Returns the regions with
# the TF name and the ordering used for all Fig. 3G/H heatmaps.

mesc_diff_cxxc <- function() {
  pk_esc  <- read_peaks(D$esc_cxxc_pk)
  pk_diff <- read_peaks(D$diff_cxxc_pk)
  u <- union_with_source(list(esc = pk_esc, diff = pk_diff))
  cov <- bw_loci(c(D$esc_cxxc_bw, D$diff_cxxc_bw), u, labels = c("ESC", "DIFF"))
  cov$source   <- u$source
  cov$baseMean <- rowMeans(cbind(cov$ESC, cov$DIFF), na.rm = TRUE)
  cov$lfc      <- log2((cov$DIFF + 1) / (cov$ESC + 1))
  cov$trend    <- "none"
  cov$trend[cov$lfc * cov$baseMean >  100] <- "up"
  cov$trend[cov$lfc * cov$baseMean < -100] <- "down"
  cov$trend <- factor(cov$trend, levels = c("down", "none", "up"))
  attr(cov, "sets") <- list(esc = pk_esc, diff = pk_diff)
  cov
}

tobias_tfbs_regions <- function(cov = mesc_diff_cxxc()) {
  tfbs <- unlist(GRangesList(lapply(TOBIAS_TFBS, function(f) {
    g <- rtracklayer::import(f); mcols(g) <- NULL; g
  })))
  tfbs$name <- rep(names(TOBIAS_TFBS), lengths(lapply(TOBIAS_TFBS, rtracklayer::import)))
  fo <- findOverlaps(tfbs, cov)
  hit <- cov[subjectHits(fo)]
  hit$name <- tfbs$name[queryHits(fo)]
  r <- GenomicRanges::reduce(hit, with.revmap = TRUE)
  r$name <- factor(vapply(r$revmap, function(i) as.character(hit$name[i][1]), ""), levels = names(TOBIAS_TFBS))
  r$ESC  <- vapply(r$revmap, function(i) hit$ESC[i][1], 0)
  r$DIFF <- vapply(r$revmap, function(i) hit$DIFF[i][1], 0)
  r$revmap <- NULL
  attr(r, "order") <- order(as.numeric(r$name) * 10000 + r$ESC)
  r
}

# Write TOBIAS footprint scores (from <motif>_all.bed) as bigWig files for
# heatmap plotting. Column 13 = 4d -LIF/-2i, column 14 = mESC (order of the
# --signal arguments given to BINDetect).
tobias_score_bigwigs <- function(dir = OUT) {
  cs <- read.table(D$mm39_chrom_sizes, col.names = c("chr", "len"))
  cols <- c(ESC = 14, DIFF = 13)
  out <- list()
  for (tf in names(TOBIAS_TFS)) {
    all_bed <- file.path(D$tobias_dir, paste0("BINDetect_", tf, "_all.bed"))
    for (cond in names(cols)) {
      f <- file.path(dir, sprintf("tobias_score_%s_%s.bw", tf, cond))
      if (!file.exists(f)) {
        s <- tobias_scores(all_bed, cols[[cond]])
        strand(s) <- "*"
        # overlapping motif hits (e.g. both strands) are merged, keeping the max score
        g <- GenomicRanges::reduce(s, with.revmap = TRUE, min.gapwidth = 0L)
        g$score <- vapply(g$revmap, function(i) max(s$score[i]), 0)
        g$revmap <- NULL
        seqlevels(g) <- cs$chr[cs$chr %in% seqlevels(g)]
        seqlengths(g) <- cs$len[match(seqlevels(g), cs$chr)]
        rtracklayer::export.bw(g, f)
      }
      out[[paste(tf, cond, sep = "_")]] <- f
    }
  }
  out
}
