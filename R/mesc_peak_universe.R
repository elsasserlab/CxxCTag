# Shared by fig2 scripts: union of mESC CxxC-CnT peaks, published mESC ATAC-seq
# peaks (GSM4766183, MACS score > 57) and mm39 CpG islands, with mean signal of
# CxxC-CnT, ATAC-seq, CpG density (CpG per 100 bp) and BS-seq CpG methylation
# (GSM1127953, E14 serum) per region.
#
# NOTE: the original notebook picked the ATAC peak file with list.files(), which
# sorted the NPC peak file (GSM4766135) first; this version explicitly uses the
# ESC peak file.

mesc_peak_universe <- function() {
  pk_cxxc <- read_peaks(D$esc_cxxc_pk)
  pk_atac <- read_peaks(D$esc_atac_pk, min_score = 57)
  cgi     <- rtracklayer::import(D$cgi_mm39)
  u <- union_with_source(list(cxxc = pk_cxxc, atac = pk_atac, cgi = cgi))

  cov <- bw_loci(c(D$esc_cxxc_bw, D$esc_atac_bw, D$cpg_density_mm39), u,
                 labels = c("CxxC", "ATAC", "CG"))
  me  <- bw_loci(D$esc_bsseq_bw, u, labels = "me")
  cov$me     <- me$me
  cov$source <- u$source
  cov$cgi    <- grepl("cgi", cov$source)
  cov$grp <- factor("both", levels = c("atac", "both", "cxxc"))
  cov$grp[grepl("cxxc", cov$source) & !grepl("atac", cov$source)] <- "cxxc"
  cov$grp[grepl("atac", cov$source) & !grepl("cxxc", cov$source)] <- "atac"
  attr(cov, "sets") <- list(cxxc = pk_cxxc, atac = pk_atac, cgi = cgi)
  cov
}
