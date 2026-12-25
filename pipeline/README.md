# Upstream processing (FASTQ → bigWig / peaks / footprints)

Everything in `data/` was produced by the steps below on the PDC Dardel cluster.
The figure scripts in `fig1/`–`fig3/` and `figS1/`–`figS3/` only consume the
outputs listed in `data/README.md`; nothing here needs to be re-run to
regenerate the figure panels.

## 1. Alignment, bigWigs and peaks — `cutntag_*.sbatch`

Elsässer-lab Snakemake CUT&Tag workflow (https://github.com/cnluzon/cutntag,
`no_spikein` target), run once per sequencing run:

| run | sbatch | genome | samples used in the paper |
|---|---|---|---|
| 2023-09-05 HEK293T | `cutntag_HEK293_hg38.sbatch` | hg38 | `HEK293T_CxxC-CnT_lowsalt_rep1–2`, `HEK293T_CxxC-CnT_highsalt_rep1–2`, `HEK293T_MBD-CnT_highsalt_rep1` |
| 2024-04-19 mESC   | `cutntag_mESC_mm39.sbatch`   | mm39 | `mESC_CxxC-CnT`, `mESC-4d-LIF2i_CxxC-CnT`, `mESC_H3K27ac-CnT`, `mESC_H3K4me3-CnT`, `mESC_KDM2A-CnT` |

Steps (exact commands in the workflow Snakefile): `bowtie2 --fast -1 R1 -2 R2`
→ `samtools view -F 4` → `picard MarkDuplicates REMOVE_DUPLICATES=TRUE` →
removal of ENCODE exclusion regions (`bedtools intersect -v`; hg38-blacklist.v2 /
mm39 excluderanges) → `bamCoverage --binSize 1 --normalizeUsing RPGC
--effectiveGenomeSize 2913022398 (hg38) | 2654621783 (mm39) --extendReads` →
`macs3 callpeak -f BAMPE -g <genome size>` per sample. `*.rpgc.bw` and
`*_peaks.narrowPeak` are built from all deduplicated reads; the workflow also
produces MAPQ > 20 (`samtools view -q 20`) BAMs, which were used for TOBIAS.

## 2. TOBIAS footprinting — `tobias_*`

TOBIAS (Bentsen et al. 2020) was run on the de-duplicated, uniquely mapped
CxxC-CnT BAMs:

* `tobias_HEK293_run_TOBIAS.sbatch` — HEK293T: `ATACorrect` → `FootprintScores`
  → `BINDetect` with the JASPAR 2022 human ChIP-seq motif collection
  (`data/hek293/tobias/JASPAR_Hs_ChIPseq_Motifs.txt`) over the consensus
  CxxC/MBD peak set (`data/hek293/tobias/CxxC_MBD_consensus_peaks_anno.hg38.bed`).
  Five libraries were given to BINDetect (MBD rep1, CxxC low-salt rep1/rep2,
  CxxC high-salt rep1/rep2, on the MAPQ > 20 BAMs); the paper uses the
  low-salt rep2 (lab id 6) CxxC-CnT footprints.
* `tobias_HEK293_score_bigwigs.sh` — converts the per-motif `_all.bed` score
  columns to bigWigs (used for `MAX_HEK293_ctrl_CxxC-CnT.footprint_score.bw`).
* `tobias_mESC_run_TOBIAS.sbatch` — mESC vs 4d −LIF/−2i: `ATACorrect` →
  `FootprintScores` → `BINDetect` with the JASPAR mouse ChIP-seq motif
  collection (`data/mesc/tobias/JASPAR_Mm_ChIPseq_Motifs.txt`) over the union
  of mESC CxxC-CnT peaks from both conditions
  (`data/mesc/tobias/mESC_CxxC-CnT_consensus_peaks.bed`). BINDetect signal
  order: 4d −LIF/−2i first, mESC second (so column 13 of `*_all.bed` is 4d,
  column 14 is mESC).
* `tobias_collect_bound_unbound.sh` — for every motif, collects sites that are
  *bound* in mESC and *unbound* in 4d (`b2u`, lost footprint) and vice versa
  (`u2b`, gained), requiring |Δscore| ≥ 0.5. `data/mesc/tobias/TFBS_lost_*.bed`
  / `TFBS_gained_Myod1.bed` are the per-motif subsets of those files.

## 3. Derived reference / external tracks

* `make_cpg_density_bigwig.R` — CpG density (CpG per bp in 100-bp windows), mm39.
* `make_hek293_rrbs_tracks.R` — ENCODE HEK293 RRBS (ENCFF001TMS, hg19) lifted to
  hg38 and split into methylated (≥ 50 %) and unmethylated (< 50 %) CpG tracks.
* `liftover_bsseq_mm9_to_mm39.R` — E14 mESC WGBS CpG methylation (GSM1127953,
  Habibi et al. 2013) lifted from mm9 to mm39.
* mESC ATAC-seq (GSM4766183, Bauer et al. 2021): raw reads were re-processed
  in-house against mm39 (5-bp-bin RPGC bigWig, MACS peaks named
  `ESC_ATAC_1_peak_*`); peaks with MACS score > 57 were used.
* `make_4dn_atac_coverage.py` + `tagalign_events.cpp` — read-mate coverage of
  the two 4DN HEK293 ATAC-seq replicates, scaled to genome mean 1
  (`4DN_ATAC_provenance.md`); the downloader fetches the derived tracks from Zenodo.
* `prepare_hek293_rrbs_sites.py` — per-site RRBS table (coverage, % methylation)
  used for the coverage-weighted island methylation of Fig. 1C / S1C.
* `cpg_island_coverage.py` — exact bigWig signal integrals within CpG islands
  (Fig. 1E, S2A); called by the figure scripts.
* CpG islands: UCSC `cpgIslandExt` tables for hg38 and mm39.
