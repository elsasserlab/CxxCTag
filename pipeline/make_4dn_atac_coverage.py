#!/usr/bin/env python3
"""Build actual read-mate coverage from 4DN tagAlign BEDs, mean 1 on chr1-22,X,Y.
Usage: python3 pipeline/make_4dn_atac_coverage.py <rep1.bed.gz> <rep2.bed.gz>
Requires C++ compiler, zlib, numpy, pyBigWig. Scratch files go to data/tmp/.
"""
from pathlib import Path
import csv
import subprocess
import sys
import numpy as np
import pyBigWig

root = Path(__file__).resolve().parents[1]
scratch = root / "data/tmp/4dn_coverage"
scratch.mkdir(parents=True, exist_ok=True)
exe = scratch / "tagalign_events"
subprocess.run(["c++", "-O3", "-std=c++11", str(root / "pipeline/tagalign_events.cpp"), "-lz", "-o", str(exe)], check=True)
chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
with pyBigWig.open(str(root / "data/hek293/HEK293T_CxxC-CnT_lowsalt_rep1.rpgc.bw")) as bw:
    sizes = [(c, bw.chroms()[c]) for c in chroms]
genome_bp = sum(n for c, n in sizes)
qc = []
for rep, filename in enumerate(sys.argv[1:], 1):
    tmp = scratch / f"rep{rep}"
    tmp.mkdir(exist_ok=True)
    result = subprocess.run([str(exe), str(tmp), str(Path(filename).resolve())], check=True, capture_output=True, text=True)
    nreads, nbases = map(int, result.stdout.strip().split())
    scale = genome_bp / nbases
    out = root / f"data/external/4DN_HEK293_ATAC.rep{rep}.mean1.hg38.bw"
    with pyBigWig.open(str(out), "w") as bw:
        bw.addHeader(sizes)
        for chrom, length in sizes:
            events = np.fromfile(tmp / f"{chrom}.events", dtype=np.uint32)
            if not len(events):
                continue
            events.sort()
            delta = np.where(events & 1, -1, 1).astype(np.int32)
            positions, first = np.unique(events >> 1, return_index=True)
            delta = np.add.reduceat(delta, first)
            depth = np.cumsum(delta)
            assert depth[-1] == 0 and depth.min() >= 0
            starts, ends = positions[:-1], positions[1:]
            values = depth[:-1]
            keep = (values > 0) & (ends > starts)
            starts, ends, values = starts[keep], ends[keep], values[keep]
            assert not len(ends) or ends.max() <= length
            for i in range(0, len(starts), 100000):
                sl = slice(i, i + 100000)
                bw.addEntries([chrom] * len(starts[sl]), starts[sl].astype(int).tolist(),
                              ends=ends[sl].astype(int).tolist(), values=(values[sl]*scale).tolist())
            print(f"rep{rep} {chrom}: {len(starts)} coverage intervals", flush=True)
    with pyBigWig.open(str(out)) as check:
        integral = sum(check.stats(c, 0, n, type="sum", exact=True)[0] or 0 for c, n in sizes)
    measured_mean = integral / genome_bp
    assert abs(measured_mean - 1) < 1e-6, measured_mean
    qc.append(dict(rep=rep, input=Path(filename).name, primary_read_mates=nreads,
                   aligned_bases=nbases, genome_bp=genome_bp, scale_to_mean1=scale,
                   verified_genome_mean=measured_mean,
                   output=out.name))
    print("wrote", out, flush=True)
with open(root / "data/external/4DN_HEK293_ATAC.coverage_provenance.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=qc[0], delimiter="\t"); w.writeheader(); w.writerows(qc)
