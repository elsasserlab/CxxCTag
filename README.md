# CxxCTag — CpG-targeted CUT&Tag footprinting

Code and processed data for

> Fotouhi O, Elsässer SJ. *A CxxC-based CUT&Tag footprinting assay reveals
> dynamic transcription factor binding during early differentiation.*
> bioRxiv (2026).

Sequencing data: GEO [GSE358505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358505).

## Layout

```
R/            shared setup (paths, palettes, helpers) sourced by every script
data/         inputs required by the figure scripts (see data/README.md)
pipeline/     upstream processing (alignment, peaks, TOBIAS) and track derivation
fig1/         Figure 1  — HEK293T: CxxC-CnT vs MBD2-CnT, CpG islands, MAX footprinting
fig2/         Figure 2  — mESC: CxxC-CnT vs ATAC-seq, chromatin marks, CpG density/methylation
fig3/         Figure 3  — mESC differentiation (4 d −LIF/−2i): footprint changes
figS1/–figS3/ Supplementary Figures S1–S3
igv/          IGV sessions for the genome-browser panels (Fig. 1A, 2A, 3A)
figures/      assembled figure pages (FigureN.pdf / .ai) and source_data.xlsx
run_all.sh    runs every panel script, assembles the figures and the source data
```

Scripts are named by figure and panel. Each one is independent (except S3C,
which needs the score bigWigs written by `fig3GH_*`), writes its PDF(s) to
`fig*/output/`, and prints the numbers quoted in the text (peak counts,
overlaps, correlation coefficients, test statistics).

| panel | script / source |
|---|---|
| 1A | `igv/fig1A_HEK293T_IQSEC1.hg38.igv_session.xml` (IGV screenshot) |
| 1B | `fig1/fig1B_venn_cgi_cxxc_mbd_atac.R` — CpG islands / CxxC low & high salt; CpG islands / CxxC / MBD2; 4DN ATAC / CxxC / MBD2 (merged loci); also writes directional peak overlaps (`fig1B_pairwise_peak_overlaps.tsv`) |
| 1C | `fig1/fig1C_signal_classes_vs_rrbs.R` — CxxC/MBD2 signal classes vs RRBS classes (alluvial), MBD2 vs CxxC island signal |
| 1D | `fig1/fig1D_heatmaps_cgi.R` |
| 1E | `fig1/fig1E_cpg_island_coverage.R` — fraction of coverage in CpG islands and genome-mean-normalized profiles (runs `pipeline/cpg_island_coverage.py`) |
| 1F | `fig1/fig1F_max_motif_logo.R` |
| 1G | `fig1/fig1G_max_footprint_heatmaps.R` — 1,230 MAX motif sites in CxxC peaks |
| 1H | `fig1/fig1H_max_footprint_vs_chip.R` — TOBIAS footprint score vs MAX ChIP-seq, motif ±500 bp |
| 2A | `igv/fig2A_mESC_Pou5f1.mm39.igv_session.xml` (IGV screenshot) |
| 2B | `fig2/fig2B_venn_cxxc_atac_cgi.R` — also writes the peak-union signal table used by 2C–I |
| 2C, 2D | `fig2/fig2CD_heatmaps_peak_union.R` |
| 2E–2I | `fig2/fig2EFGHI_scatter_cxxc_atac_cpg_methylation.R` — incl. partial Spearman correlation |
| 3A | `igv/fig3A_mESC_Nanog_Des.mm39.igv_session.xml` (IGV screenshot; needs `fig3/output/` from 3CD and 3GH) |
| 3B | `fig3/fig3B_venn_cxxc_lif2i_vs_4d.R` |
| 3C, 3D | `fig3/fig3CD_scatter_MA_cxxc_lif2i_vs_4d.R` — also writes increased/decreased peak BEDs |
| 3E | `fig3/fig3E_bindetect_volcano.R` |
| 3F | `fig3/fig3F_aggregate_footprints.R` |
| 3G, 3H | `fig3/fig3GH_heatmaps_cxxc_and_footprint_log2fc.R` — CxxC and differential footprint-score heatmaps with motif-subset profiles (±SE across regions); writes the per-motif TOBIAS score bigWigs |
| S1A, S1B | `figS1/figS1AB_hek293t_library_concordance.R` |
| S1C | `figS1/figS1C_rrbs_recall.R` — recall of RRBS reference classes, CxxC/MBD2/ATAC signal distributions |
| S2A | `figS2/figS2A_mesc_cpg_island_coverage.R` |
| S2B | `figS2/figS2B_heatmaps_ordered_by_cgi.R` |
| S3A | `figS3/figS3A_venn_cxxc_lif2i_4d_cgi.R` |
| S3B | `figS3/figS3B_boxplot_cxxc_at_changed_tfbs.R` |
| S3C | `figS3/figS3C_heatmaps_raw_footprint_scores.R` |

Genome-browser panels were drawn in IGV (2.19.9) from the sessions in `igv/`
(paths are relative to the session file; open after running the fig3 scripts
for 3A). `assemble_figures.py` (Python 3, PyMuPDF) places the panel PDFs on
A4 pages with panel letters, leaving space for the IGV panels, and writes
`figures/FigureN.pdf` plus a PDF-compatible `figures/FigureN.ai`; the final
figures of the paper were laid out in Illustrator from these pages.

Every script also writes the numbers it draws to `fig*/output/*.source.tsv`;
`make_source_data.py` collects them into `figures/source_data.xlsx` (one sheet
per panel; heatmaps as the row-downsampled, colour-clipped matrices that are
actually drawn).

Human ATAC-seq comparisons use the 4DN HEK293 experiment **4DNES694VKB2**:
fold-change signal for 1A/1D, optimal peaks for 1B, and read coverage derived
from both replicates for 1E/S1C. See `pipeline/4DN_ATAC_provenance.md`.

## Requirements

R ≥ 4.3 with Bioconductor `rtracklayer`, `GenomicRanges`, and CRAN `ggplot2`,
`ggpubr`, `ggrastr`, `ragg`, `reshape2`, `ggrepel`, `ggseqlogo`, `ggalluvial`,
`eulerr`, plus the Elsässer-lab packages
[`wigglescout`](https://github.com/cnluzon/wigglescout) (≥ 0.21) and
[`bedscout`](https://github.com/cnluzon/bedscout):

```r
remotes::install_github(c("cnluzon/wigglescout", "cnluzon/bedscout"))
```

Python 3 with `pyBigWig` (Fig. 1E / S2A), `pymupdf` (figure assembly) and
`openpyxl` (source data).

Figures were generated with R 4.6.0, wigglescout 0.21.2, bedscout 0.0.0.9009,
ggplot2 4.0.3.

```sh
cd data && ./download_data.sh && cd ..   # large files not tracked by git
./run_all.sh
```

Upstream processing (bowtie2 / MACS3 / deepTools via the lab's
[cutntag](https://github.com/cnluzon/cutntag) Snakemake workflow, and TOBIAS
footprinting) is documented in `pipeline/README.md`; its outputs are included in
`data/` so the figure scripts can be run without re-running it.

## License

MIT (see `LICENSE`).
