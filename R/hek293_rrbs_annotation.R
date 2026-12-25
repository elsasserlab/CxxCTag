# Coverage-weighted island methylation from measured RRBS sites only.
# No extra read-depth threshold; site counts and coverage are exported for audit.
hek293_rrbs_annotation <- function(cgi) {
  f <- P("data/external/ENCFF001TMS_HEK293_RRBS.sites.hg38.tsv.gz")
  x <- read.delim(f)
  sites <- GRanges(x$chrom, IRanges(x$start + 1, x$end),
                   coverage = x$coverage, methylation = x$methylation)
  hits <- findOverlaps(cgi, sites, ignore.strand = TRUE)
  q <- queryHits(hits); s <- subjectHits(hits)
  n <- tabulate(q, nbins = length(cgi))
  coverage <- numeric(length(cgi)); meth <- rep(NA_real_, length(cgi))
  den <- tapply(sites$coverage[s], q, sum)
  num <- tapply(sites$coverage[s] * sites$methylation[s], q, sum)
  idx <- as.integer(names(den))
  coverage[idx] <- den
  meth[idx] <- num / den
  type <- rep("no RRBS data", length(cgi))
  type[!is.na(meth) & meth < 30] <- "unmethylated (<30%)"
  type[!is.na(meth) & meth >= 30 & meth <= 70] <- "mixed (30-70%)"
  type[!is.na(meth) & meth > 70] <- "methylated (>70%)"
  data.frame(rrbs_sites = n, rrbs_coverage = coverage, rrbs_methylation_pct = meth,
             rrbs_class = factor(type, levels = c("unmethylated (<30%)", "methylated (>70%)",
                                                  "mixed (30-70%)", "no RRBS data")))
}
