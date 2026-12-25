#!/usr/bin/env Rscript
# Figure 1B: overlap of CxxC-CnT / MBD-CnT peaks with CpG islands and HEK293
# ATAC-seq peaks (HEK293T, hg38). CxxC-CnT peak sets are the peaks reproduced
# in both replicates of a condition.
#   top:    CpG islands, CxxC low salt, CxxC high salt
#   middle: CpG islands, CxxC low salt, MBD2
#   bottom: HEK293 ATAC (4DN optimal peaks), CxxC low salt, MBD2
# The bottom diagram counts merged union loci (R/peak_overlap_euler.R); the
# directional peak overlaps quoted in the text (e.g. 7,805/8,223 CxxC peaks
# overlapping ATAC, 58/1,159 MBD2 peaks overlapping CxxC) count original peaks
# and are written to fig1B_pairwise_peak_overlaps.tsv.
script_dir <- local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)]); if (length(f)) dirname(f[1]) else "." })
source(file.path(script_dir, "..", "R", "setup.R"))
source(P("R/hek293_cgi_annotation.R"))
source(P("R/peak_overlap_euler.R"))

cgi <- hek293_cgi_annotation()
atac <- read_peaks(D$hek_atac_pk)
atac <- GenomeInfoDb::keepStandardChromosomes(atac, pruning.mode = "coarse")
stopifnot(length(atac) > 0, "chr1" %in% seqlevels(atac))

for (f in c(D$hek_cxxc_low_pk, D$hek_cxxc_high_pk, D$hek_mbd_pk))
  cat(sprintf("%-45s %6d peaks\n", basename(f), length(read_peaks(f))))
pk_low  <- reproducible_peaks(D$hek_cxxc_low_pk)
pk_high <- reproducible_peaks(D$hek_cxxc_high_pk)
pk_mbd  <- read_peaks(D$hek_mbd_pk)

cat("CpG islands:", length(cgi), "\n")
cat("reproducible peaks: CxxC low salt", length(pk_low), " CxxC high salt", length(pk_high),
    " MBD", length(pk_mbd), " ATAC (4DN optimal):", length(atac), "\n")

p_top <- plot_euler(list(cgi, pk_low, pk_high),
                    names = c("CpG islands", "CxxC low salt", "CxxC high salt"),
                    fills = c("white", light[1], light[3]))
p_middle <- plot_euler(list(cgi, pk_low, pk_mbd),
                       names = c("CpG islands", "CxxC low salt", "MBD2"),
                       fills = c("white", light[1], light[5]))
bottom <- peak_overlap_euler(list(atac, pk_low, pk_mbd),
                             c("ATAC HEK293 (4DN)", "CxxC low salt", "MBD2"),
                             c(light[4], light[1], light[5]))
write.table(bottom$counts, file.path(OUT, "fig1B_atac_union_loci.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
save_source(rbind(cbind(diagram = "top: CpG islands / CxxC low / CxxC high",
                        euler_source(list(cgi, pk_low, pk_high), c("CpG islands", "CxxC low salt", "CxxC high salt"))),
                  cbind(diagram = "middle: CpG islands / CxxC low / MBD2",
                        euler_source(list(cgi, pk_low, pk_mbd), c("CpG islands", "CxxC low salt", "MBD2"))),
                  data.frame(diagram = "bottom: ATAC / CxxC low / MBD2 (merged union loci)",
                             compartment = bottom$counts$intersection, count = bottom$counts$union_loci)),
            "fig1B_venn_compartments")
print(bottom$counts)

# Padding keeps external Euler labels away from panel/page edges.
capture <- function(p) grid::grobTree(grid::grid.grabExpr(print(p)),
                                    vp = grid::viewport(width = 0.85, height = 0.85))
panels <- lapply(list(p_top, p_middle, bottom$plot), capture)

save_panel(panels[[1]], "fig1B_venn_cgi_cxxc_low_high", 4.5, 4)
save_panel(panels[[2]], "fig1B_venn_cgi_cxxc_mbd", 4.5, 4)
save_panel(panels[[3]], "fig1B_venn_atac_cxxc_mbd", 4.5, 4)
save_panel(ggarrange(plotlist = panels, ncol = 3), "fig1B_tripartite", 13.5, 4)

# Directional overlaps on original peaks (each query peak counted once)
sets <- list(CxxC_low_salt = pk_low, CxxC_high_salt = pk_high, MBD2 = pk_mbd,
             CpG_islands = cgi, ATAC_HEK293_4DN = atac)
pairwise <- do.call(rbind, lapply(names(sets), function(q) do.call(rbind, lapply(names(sets), function(r) {
  n <- sum(overlapsAny(sets[[q]], sets[[r]], ignore.strand = TRUE))
  data.frame(query = q, reference = r, query_total = length(sets[[q]]), query_overlapping = n,
             percent_query = 100 * n / length(sets[[q]]))
}))))
write.table(pairwise, file.path(OUT, "fig1B_pairwise_peak_overlaps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
save_source(pairwise, "fig1B_pairwise_peak_overlaps")
print(pairwise[pairwise$query != pairwise$reference, ], digits = 3)
