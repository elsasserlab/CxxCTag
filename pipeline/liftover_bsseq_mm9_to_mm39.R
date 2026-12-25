#!/usr/bin/env Rscript
# Regenerates data/external/GSM1127953_DNA_CpG_E14_serum_rep.bedGraph.mm39.bw
# (whole-genome bisulfite CpG methylation, E14 mESC in serum/LIF, Habibi et al.
# 2013, GSE41923) by lifting the mm9 bedGraph to mm39.
#
# Usage: Rscript liftover_bsseq_mm9_to_mm39.R GSM1127953_DNA_CpG_E14_serum_rep.bedGraph.gz mm9ToMm39.over.chain
suppressPackageStartupMessages({ library(rtracklayer); library(GenomicRanges); library(BSgenome.Mmusculus.UCSC.mm39) })
args <- commandArgs(TRUE)
g <- import(args[1], format = "bedGraph")
lifted <- liftOver(g, import.chain(args[2]))
lifted <- unlist(lifted[lengths(lifted) == 1])
lifted <- lifted[!duplicated(paste0(seqnames(lifted), ":", start(lifted)))]
seqlevels(lifted, pruning.mode = "coarse") <- seqlevels(BSgenome.Mmusculus.UCSC.mm39)
seqlengths(lifted) <- seqlengths(BSgenome.Mmusculus.UCSC.mm39)[seqlevels(lifted)]
export.bw(sort(lifted), "GSM1127953_DNA_CpG_E14_serum_rep.bedGraph.mm39.bw")
