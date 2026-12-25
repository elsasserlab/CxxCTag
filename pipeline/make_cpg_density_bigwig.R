#!/usr/bin/env Rscript
# Regenerates data/genome/CpG_density.100bp.mm39.bw: number of CpG dinucleotides
# per 100-bp window divided by 100 (i.e. CpG per bp), for the mm39 assembly.
# Requires BSgenome.Mmusculus.UCSC.mm39.
suppressPackageStartupMessages({
  library(BSgenome.Mmusculus.UCSC.mm39)
  library(rtracklayer)
})
genome <- BSgenome.Mmusculus.UCSC.mm39
chrs <- paste0("chr", c(1:19, "X", "Y", "M"))
out <- GRangesList(lapply(chrs, function(chr) {
  tiles <- tileGenome(seqlengths(genome)[chr], tilewidth = 100, cut.last.tile.in.chrom = TRUE)
  v <- Views(genome[[chr]], ranges(tiles))
  n <- vcountPattern("CG", v)
  tiles$score <- n / 100
  tiles
}))
out <- unlist(out)
seqlengths(out) <- seqlengths(genome)[seqlevels(out)]
export.bw(out, "CpG_density.100bp.mm39.bw")
