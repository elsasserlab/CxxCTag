# Shared by the fig1 / figS1 scripts: quantify CxxC-CnT (mean of the two low-salt
# replicates) and MBD-CnT signal over hg38 CpG islands and classify each island
# by the CxxC/MBD ratio.
# Categories describe enrichment, not methylation estimates or calls.
# Signal depends on CpG content, unmethylation state and accessibility;
# accessibility alone does not explain CxxC targeting.
#   CxxC-dominant : CxxC >> MBD
#   MBD-dominant  : MBD >> CxxC
#   dual-enriched: both signals high, without a dominant ratio
#   undetected : remaining islands (operational label, not necessarily zero signal)
# Returns a GRanges with columns MBD, CxxC, type.

hek293_cgi_annotation <- function() {
  cgi <- rtracklayer::import(D$cgi_hg38)
  cov <- bw_loci(c(D$hek_mbd_bw, D$hek_cxxc_low_bw), cgi, labels = c("MBD", "CxxC1", "CxxC2"))
  cov$CxxC <- rowMeans(cbind(cov$CxxC1, cov$CxxC2), na.rm = TRUE)
  # drop a handful of extreme outlier islands (as in the original analysis)
  cov <- cov[pmax(cov$MBD, cov$CxxC) < 10000]
  cov$type <- "undetected"
  cov$type[cov$CxxC > 10 & cov$MBD > 10] <- "dual-enriched"
  cov$type[(cov$CxxC + 1) / (cov$MBD + 1) > 10] <- "CxxC-dominant"
  cov$type[(cov$MBD + 1) / (cov$CxxC + 1) > 10] <- "MBD-dominant"
  cov$type <- factor(cov$type, levels = c("CxxC-dominant", "MBD-dominant", "dual-enriched", "undetected"))
  cov
}
