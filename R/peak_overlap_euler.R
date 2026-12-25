# Define mutually exclusive intersections on merged genomic loci. This avoids
# negative inferred compartments when one ATAC peak overlaps several CxxC peaks.
# Counts describe union loci, not the original number of peaks in each file.
peak_overlap_euler <- function(sets, labels, fills) {
  names(sets) <- labels
  loci <- reduce(unlist(GRangesList(lapply(sets, function(x) { mcols(x) <- NULL; strand(x) <- "*"; x })), use.names = FALSE))
  membership <- vapply(sets, function(x) overlapsAny(loci, x, ignore.strand = TRUE), logical(length(loci)))
  keys <- apply(membership, 1, function(x) paste(labels[x], collapse = "&"))
  counts <- table(keys)
  fit <- eulerr::euler(setNames(as.numeric(counts), names(counts)), input = "disjoint", shape = "ellipse")
  list(plot = plot(fit, fills = fills, quantities = TRUE),
       counts = data.frame(intersection = names(counts), union_loci = as.integer(counts)))
}
