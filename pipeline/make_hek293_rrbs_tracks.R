#!/usr/bin/env Rscript
# Regenerates the ENCODE HEK293 RRBS tracks used in Fig. 1D and S1:
#   data/external/ENCFF001TMS_HEK293_RRBS.me-plus.hg38.bw   % methylation at CpGs with >= 50 % methylation
#   data/external/ENCFF001TMS_HEK293_RRBS.me-minus.hg38.bw  % unmethylation (100 - % methylation) at CpGs with < 50 % methylation
# Source: ENCODE ENCFF001TMS (ENCSR087IEW, HEK293 RRBS, Myers lab; hg19
# "methylation state at CpG" bed; column 11 = % methylation, column 10 = coverage).
# The CpG positions were lifted from hg19 to hg38 with the UCSC chain.
#
# Usage: Rscript make_hek293_rrbs_tracks.R ENCFF001TMS.bed.gz hg19ToHg38.over.chain
suppressPackageStartupMessages({ library(rtracklayer); library(GenomicRanges); library(BSgenome.Hsapiens.UCSC.hg38) })
args <- commandArgs(TRUE)
bed <- read.table(args[1], sep = "\t")
g <- GRanges(bed$V1, IRanges(bed$V2 + 1, bed$V3), meth = bed$V11)
g38 <- unlist(liftOver(g, import.chain(args[2])))
g38 <- g38[!duplicated(g38)]
seqlevels(g38, pruning.mode = "coarse") <- seqlevels(BSgenome.Hsapiens.UCSC.hg38)[1:24]
seqlengths(g38) <- seqlengths(BSgenome.Hsapiens.UCSC.hg38)[seqlevels(g38)]

mep <- g38[g38$meth >= 50]; mep$score <- mep$meth
mem <- g38[g38$meth <  50]; mem$score <- 100 - mem$meth
export.bw(sort(mep[, "score"]), "ENCFF001TMS_HEK293_RRBS.me-plus.hg38.bw")
export.bw(sort(mem[, "score"]), "ENCFF001TMS_HEK293_RRBS.me-minus.hg38.bw")
