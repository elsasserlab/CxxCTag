# Data files

Only the files actually read by the figure scripts are kept here. Checksums of
all files are in `md5sums.txt` (`cd data && md5sum -c md5sums.txt`).

Files larger than GitHub's 100 MB limit are **not committed** (see
`.gitignore`); run `data/download_data.sh` to fetch them (GEO series
[GSE358505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358505) for
this study's tracks, and [Zenodo 10.5281/zenodo.25642654](https://doi.org/10.5281/zenodo.25642654)
for seven derived bigWigs). The downloader fetches only missing files, directly,
without downloading the Zenodo code ZIP. The original 4DN fold-change and GEO
MAX ChIP-seq tracks are fetched from their source repositories.

## hek293/ — HEK293T CxxC-CnT / MBD-CnT (hg38), this study

All libraries are untreated HEK293T cells (sequencing run 230905_VH00349_149);
the lab sample names contain "Aza" for historical reasons but no 5-azacytidine
treatment was performed. "lowsalt" = 150 mM NaCl binding buffer, "highsalt" =
300 mM NaCl; binding for 1 h (RT) or 16 h (4 °C). Replicates are numbered by
sequencing depth. Each library has `<name>.rpgc.bw` (all deduplicated reads)
and `<name>_peaks.narrowPeak`; the files are identical to the GEO processed
files `GSM<id>_<name>.hg38.rpgc.bw` / `..._peaks.narrowPeak.gz`.

| library | GEO sample | lab id | binding | dedup. read pairs (MAPQ > 20) | used in |
|---|---|---|---|---|---|
| `HEK293T_CxxC-CnT_lowsalt_rep1` | GSM10264512 | 14_Omid_Aza_CxxC_LowSalt_16h | 150 mM, 16 h | 2.81 M (1.46 M) | Fig. 1B–E, 1G, S1 |
| `HEK293T_CxxC-CnT_lowsalt_rep2` | GSM10264513 | 6_Omid_ctrl_CxxC_LowSalt_16h | 150 mM, 16 h | 2.52 M (1.09 M) | Fig. 1B–E, 1G–H (TOBIAS), S1 |
| `HEK293T_CxxC-CnT_highsalt_rep1` | GSM10264514 | 16_Omid_Aza_CxxC_HighSalt_16h | 300 mM, 16 h | 2.14 M (0.60 M) | Fig. 1B, 1D–E, S1 |
| `HEK293T_CxxC-CnT_highsalt_rep2` | GSM10264515 | 8_Omid_ctrl_CxxC_HighSalt_16h | 300 mM, 16 h | 2.78 M (0.34 M) | Fig. 1B, 1D–E, S1 |
| `HEK293T_MBD-CnT_highsalt_rep1` | GSM10264516 | 12_Omid_Aza_MBD_HighSalt_16h | 300 mM, 16 h | 1.06 M (0.54 M) | Fig. 1B–D, S1 |

Replicate selection: the 16-h binding libraries were used, two replicates per
CxxC-CnT condition. The 1-h low-salt libraries (lab ids 5, 13) were dropped
after a genome-wide PCA separated them from the 16-h ones; the remaining nine
libraries of the run (MBD-CnT at 150 mM or 1 h; CxxC-CnT 300 mM 1 h) yielded
< 0.1 M unique read pairs and were not used.

| file | description |
|---|---|
| `tobias/MAX_HEK293T_CxxC-CnT_lowsalt_rep2.footprint_{bound,unbound}.bed` | TOBIAS BINDetect MAX motif sites in the CxxC/MBD consensus peaks, bound / unbound in low-salt rep2 |
| `tobias/MAX_HEK293T_CxxC-CnT_lowsalt_rep2.footprint_score.bw` | TOBIAS footprint score of MAX sites (low-salt rep2) |
| `tobias/CxxC_MBD_consensus_peaks_anno.hg38.bed` | consensus peak set used for TOBIAS (union of CxxC-CnT low-salt rep1/rep2 and MBD-CnT peaks) |
| `tobias/JASPAR_Hs_ChIPseq_Motifs.txt` | JASPAR 2022 human ChIP-seq motif collection (TOBIAS input) |

RPGC bigWigs: deduplicated reads, 1× genome coverage normalised (`bamCoverage --binSize 1`). Peaks: MACS3 (`-f BAMPE`).

## mesc/ — mESC CUT&Tag (mm39), this study

| file | GEO sample | description |
|---|---|---|
| `mESC_CxxC-CnT.rpgc.bw` (56 MB, not in git), `_peaks.narrowPeak` | GSM10264517 | CxxC-Tn5 CUT&Tag, E14 mESC (2i/LIF) (OFseq66) |
| `mESC-4d-LIF2i_CxxC-CnT.rpgc.bw` (78 MB, not in git), `_peaks.narrowPeak` | GSM10264521 | CxxC-Tn5 CUT&Tag, mESC 4 d after LIF/2i withdrawal (OFseq74) |
| `mESC_H3K27ac-CnT.rpgc.bw`, `_peaks.narrowPeak` | GSM10264519 | H3K27ac CUT&Tag, mESC (OFseq73) |
| `mESC_H3K4me3-CnT.rpgc.bw`, `_peaks.narrowPeak` | GSM10264518 | H3K4me3 CUT&Tag, mESC (OFseq71) |
| `mESC_KDM2A-CnT.rpgc.bw`, `_peaks.narrowPeak` | GSM10264520 | KDM2A CUT&Tag, mESC (OFseq69) |
| `tobias/mESC_CxxC-CnT_corrected.bw` (182 MB, not in git) | — | TOBIAS ATACorrect Tn5-bias-corrected CxxC-CnT signal, mESC |
| `tobias/mESC-4d-LIF2i_CxxC-CnT_corrected.bw` (186 MB, not in git) | — | same, 4 d −LIF/−2i |
| `tobias/mESC_CxxC-CnT_consensus_peaks.bed` | — | union of mESC and 4 d CxxC-CnT peaks (TOBIAS region set) |
| `tobias/BINDetect_results.txt`, `BINDetect_figures.pdf` | — | TOBIAS BINDetect differential footprinting output (4 d vs mESC) |
| `tobias/BINDetect_<motif>_all.bed` | — | all motif sites with footprint scores (col 13 = 4 d, col 14 = mESC) for Pou5f1::Sox2, Sox2, Esrrb, Myod1 |
| `tobias/TFBS_lost_<motif>.bed`, `TFBS_gained_Myod1.bed` | — | sites bound in mESC/unbound in 4 d (lost) or vice versa (gained), \|Δscore\| ≥ 0.5 |
| `tobias/BINDetect_bound_unbound_stats.txt` | — | number of lost / gained sites per motif |
| `tobias/JASPAR_Mm_ChIPseq_Motifs.txt` | — | JASPAR 2022 mouse ChIP-seq motif collection (TOBIAS input) |

## external/ — published data

`ENCFF001TMS_HEK293_RRBS.sites.hg38.tsv.gz` contains 1,139,196 measured RRBS
site records (0-based start, end, read coverage, percentage methylation), extracted
from the archived `ENCFF001TMS.hg38.bed` hg19-to-hg38 lift by
`pipeline/prepare_hek293_rrbs_sites.py`. Six duplicated lifted coordinates retain
the highest-coverage record. Unlike the split bigWigs, this retains read coverage
for Fig. 1C's coverage-weighted island methylation. No new read-depth filter is
applied; no-coverage islands are labelled separately. Per-island site counts,
coverage, methylation and classifications are exported alongside panel C.

| file | source | description |
|---|---|---|
| `4DNFIJU9H3YV_HEK293_ATAC.fc.hg38.bw` | 4DNES694VKB2, HEK293 no-treatment control | Merged-replicate fold-change signal for Fig. 1A/D; mean 0.56487, labelled FC, not used as coverage. |
| `4DNFIXKN3IJB_HEK293_ATAC.optimal.hg38.bb` | Same 4DN experiment | 229,948 optimal peak calls for Fig. 1B; native UCSC names, hg38. |
| `4DN_HEK293_ATAC.rep{1,2}.mean1.hg38.bw` | Derived from read-position BEDs 4DNFI8XQ2M8X / 4DNFIJG7OLQ4 | Actual aligned read-mate coverage, mean 1 on chr1–22,X,Y; E and S1C. See `pipeline/4DN_ATAC_provenance.md`. |
| `ENCFF001TMS_HEK293_RRBS.me-plus.hg38.bw`, `.me-minus.hg38.bw` | ENCODE [ENCFF001TMS](https://www.encodeproject.org/files/ENCFF001TMS/) (ENCSR087IEW, Myers lab) | HEK293 RRBS; % methylation at CpGs ≥ 50 % methylated (me+) and % unmethylation at CpGs < 50 % (me−), lifted hg19→hg38 (`pipeline/make_hek293_rrbs_tracks.R`) |
| `GSM8590390_THC0720GPZN_MAX_ChIP1_hg38_PE.bw` (314 MB, not in git) | GEO [GSM8590390](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8590390) | MAX ChIP-seq, HEK293, hg38 (GEO supplementary bigWig, unchanged) |
| `GSM4766183_ESC_ATAC.bs5.mm39.bw` (322 MB, not in git), `GSM4766183_ESC_ATAC_peaks.narrowPeak` | GEO [GSM4766183](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4766183) (GSE157448, Bauer et al. 2021) | mESC ATAC-seq re-processed in-house on mm39 (RPGC, 5-bp bins; MACS peaks) |
| `GSM1127953_DNA_CpG_E14_serum_rep.bedGraph.mm39.bw` (107 MB, not in git) | GEO [GSM1127953](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1127953) (GSE41923, Habibi et al. 2013) | E14 mESC (serum/LIF) WGBS CpG methylation, lifted mm9→mm39 (`pipeline/liftover_bsseq_mm9_to_mm39.R`) |

## genome/

| file | description |
|---|---|
| `CpG_islands.hg38.bed`, `CpG_islands.mm39.bed` | UCSC cpgIslandExt |
| `CpG_density.100bp.mm39.bw` (130 MB, not in git) | CpG per bp in 100-bp windows (`pipeline/make_cpg_density_bigwig.R`) |
| `mm39.chrom.sizes` | UCSC |
