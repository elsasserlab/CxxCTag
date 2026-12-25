#!/usr/bin/env python3
"""Exact bigWig coverage integrals on shared primary chromosomes (missing = 0).
Writes fig1/output/fig1E_coverage_qc.tsv (HEK293T, hg38), or
figS2/output/figS2A_coverage_qc.tsv (mESC, mm39) with --mesc.
"""
from pathlib import Path
import argparse
import csv
import math
import pyBigWig

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--mesc", action="store_true", help="Compare mESC CxxC and ATAC on mm39 chr1-19,X,Y")
args = parser.parse_args()
TRACKS = [
    (f"CxxC {salt} rep{i}", ROOT / f"data/hek293/HEK293T_CxxC-CnT_{salt}salt_rep{i}.rpgc.bw")
    for salt in ["low", "high"] for i in [1, 2]
] + [(f"ATAC HEK293 rep{i}", ROOT / f"data/external/4DN_HEK293_ATAC.rep{i}.mean1.hg38.bw") for i in [1, 2]]
CHRS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
island_file = ROOT / "data/genome/CpG_islands.hg38.bed"
out = ROOT / "fig1/output/fig1E_coverage_qc.tsv"
if args.mesc:
    TRACKS = [
        ("CxxC-CnT", ROOT / "data/mesc/mESC_CxxC-CnT.rpgc.bw"),
        ("ATAC", ROOT / "data/external/GSM4766183_ESC_ATAC.bs5.mm39.bw"),
    ]
    CHRS = [f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"]
    island_file = ROOT / "data/genome/CpG_islands.mm39.bed"
    out = ROOT / "figS2/output/figS2A_coverage_qc.tsv"

def native(chrom, sizes):
    return chrom if chrom in sizes else chrom.removeprefix("chr")

islands = {c: [] for c in CHRS}
with open(island_file) as f:
    for line in f:
        c, s, e, *_ = line.rstrip().split("\t")
        if c in islands:
            islands[c].append((int(s), int(e)))
for c in CHRS:
    merged = []
    for s, e in sorted(islands[c]):
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(e, merged[-1][1]))
        else:
            merged.append((s, e))
    islands[c] = merged

reference = None
rows = []
for label, path in TRACKS:
    with pyBigWig.open(str(path)) as bw:
        sizes = bw.chroms()
        lengths = {c: sizes[native(c, sizes)] for c in CHRS}
        if reference is None:
            reference = lengths
        assert lengths == reference, "Chromosome sizes do not match"
        genome_sum, cgi_sum = 0.0, 0.0
        for c in CHRS:
            chrom = native(c, sizes)
            value = bw.stats(chrom, 0, lengths[c], type="sum", exact=True)[0]
            genome_sum += value or 0.0
            for s, e in islands[c]:
                value = bw.stats(chrom, s, e, type="sum", exact=True)[0]
                cgi_sum += value or 0.0
        genome_bp = sum(lengths.values())
        mean = genome_sum / genome_bp
        assert math.isfinite(mean) and mean > 0
        rows.append(dict(sample=label, file=str(path.relative_to(ROOT)), genome_bp=genome_bp,
                         cgi_union_bp=sum(e-s for v in islands.values() for s, e in v),
                         genome_signal_sum=genome_sum, cgi_signal_sum=cgi_sum,
                         original_genome_mean=mean, scale_to_mean1=1/mean,
                         normalized_genome_mean=mean*(1/mean),
                         percent_coverage_in_cgi=100*cgi_sum/genome_sum))
        print(label, "genome mean:", round(mean, 6), "CGI coverage %:", round(100*cgi_sum/genome_sum, 3))
out.parent.mkdir(exist_ok=True)
with open(out, "w") as f:
    writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
