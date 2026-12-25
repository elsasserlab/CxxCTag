#!/usr/bin/env python3
"""Extract chr/start/end/coverage/%methylation from the existing hg38 RRBS BED.

Usage: python3 pipeline/prepare_hek293_rrbs_sites.py <lifted BED> <output.tsv.gz>
Input is the archived hg19-to-hg38 lift of ENCODE ENCFF001TMS. No zero-filling,
coverage filtering or re-estimation of the deposited rounded percentages.
At duplicate lifted coordinates retain the highest-coverage record (six sites).
"""
import csv
import gzip
import sys

sites = {}
duplicates = 0
with open(sys.argv[1]) as src:
    for line in src:
        f = line.rstrip().split("\t")
        key = (f[0], int(f[1]), int(f[2]))
        coverage, methylation = int(f[9]), float(f[10])
        if coverage <= 0 or not 0 <= methylation <= 100:
            raise ValueError(f"Invalid coverage/methylation at {key}")
        if key in sites:
            duplicates += 1
            if coverage <= sites[key][0]:
                continue
        sites[key] = (coverage, methylation)
with gzip.open(sys.argv[2], "wt") as dst:
    writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
    writer.writerow(["chrom", "start", "end", "coverage", "methylation"])
    for key, values in sites.items():
        writer.writerow([*key, *values])
print(f"wrote {len(sites)} measured sites; {duplicates} duplicate records resolved to highest coverage")
