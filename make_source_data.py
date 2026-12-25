#!/usr/bin/env python3
"""Collect the *.source.tsv tables written by the panel scripts into
figures/source_data.xlsx, one sheet per panel (plus a README sheet).

The tables contain the numbers as drawn: for heatmaps the row-downsampled
(<= 200 blocks) and colour-clipped matrix produced by wigglescout, for average
profiles the per-bin mean and standard error, for Euler diagrams the
compartment counts, for scatter/box plots the per-region values. Panels 1A, 2A
and 3A are IGV screenshots (igv/) and have no source table.

Usage: python3 make_source_data.py          (after run_all.sh)
"""
import csv, os, sys
from openpyxl import Workbook
from openpyxl.styles import Font

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "figures", "source_data.xlsx")

def P(*p): return os.path.join(ROOT, *p)

# (sheet name <= 31 chars, tsv, description)
PANELS = [
    ("Fig1B_venn", P("fig1/output/fig1B_venn_compartments.source.tsv"),
     "Fig. 1B: compartment counts of the three Euler diagrams (top/middle: intersection regions; bottom: merged union loci)"),
    ("Fig1B_peak_overlaps", P("fig1/output/fig1B_pairwise_peak_overlaps.source.tsv"),
     "Fig. 1B / text: directional overlaps on original peaks (query peaks overlapping >= 1 reference feature)"),
    ("Fig1C_alluvial", P("fig1/output/fig1C_alluvial.source.tsv"),
     "Fig. 1C left: CpG islands per CUT&Tag signal class x RRBS class"),
    ("Fig1C_scatter", P("fig1/output/fig1C_scatter.source.tsv"),
     "Fig. 1C right: mean MBD2-CnT and CxxC-CnT (low-salt mean) RPGC per CpG island and signal class"),
    ("Fig1D_heatmaps", P("fig1/output/fig1D_heatmaps.source.tsv"),
     "Fig. 1D: heatmap values as drawn (row blocks from bottom x 100-bp bins, island centre +/- 2.5 kb) for each track"),
    ("Fig1E_fraction", P("fig1/output/fig1E_fraction.source.tsv"),
     "Fig. 1E left: percent of integrated coverage within CpG islands per track"),
    ("Fig1E_profiles", P("fig1/output/fig1E_profiles.source.tsv"),
     "Fig. 1E right: island-centred average profiles (signal / genome-wide mean), mean and SE per 100-bp bin"),
    ("Fig1F_MAX_pfm", P("fig1/output/fig1F_max_pfm.source.tsv"),
     "Fig. 1F: JASPAR MAX position frequency matrix drawn as sequence logo"),
    ("Fig1G_heatmaps", P("fig1/output/fig1G_heatmaps.source.tsv"),
     "Fig. 1G: heatmap values as drawn over 1,230 MAX motif sites (+/- 2.5 kb), four tracks"),
    ("Fig1H_scatter", P("fig1/output/fig1H_scatter.source.tsv"),
     "Fig. 1H: mean TOBIAS MAX footprint score and MAX ChIP-seq signal (motif +/- 500 bp) per site, log2 values plotted"),
    ("Fig2B_venn", P("fig2/output/fig2B_venn_compartments.source.tsv"),
     "Fig. 2B: Euler compartment counts (CxxC peaks, ATAC peaks, CpG islands)"),
    ("Fig2C_heatmaps", P("fig2/output/fig2C_heatmaps.source.tsv"),
     "Fig. 2C: heatmap values as drawn (10,000 sampled union regions, +/- 2.5 kb): CxxC-CnT, ATAC-seq"),
    ("Fig2D_heatmaps", P("fig2/output/fig2D_heatmaps.source.tsv"),
     "Fig. 2D: heatmap values as drawn: H3K27ac, H3K4me3, KDM2A, CpG density"),
    ("Fig2CD_row_order", P("fig2/output/fig2CD_row_order.source.tsv"),
     "Fig. 2C/D: the 10,000 sampled regions in heatmap row order (bottom to top) with peak-membership group"),
    ("Fig2EFGHI_scatter", P("fig2/output/fig2EFGHI_scatter.source.tsv"),
     "Fig. 2E-I: per-region CxxC-CnT, ATAC-seq, CpG density, CpG methylation and CpG-island overlap over the peak union"),
    ("Fig2EFGHI_correlations", P("fig2/output/fig2EFGHI_correlations.source.tsv"),
     "Fig. 2E-I: Spearman correlations shown in the panels / text, incl. partial correlation"),
    ("Fig3B_venn", P("fig3/output/fig3B_venn_compartments.source.tsv"),
     "Fig. 3B: Euler compartment counts (CxxC peaks LIF/2i vs 4d -LIF/-2i)"),
    ("Fig3CD_scatter_MA", P("fig3/output/fig3CD_scatter_MA.source.tsv"),
     "Fig. 3C/D: per-region CxxC-CnT RPGC in LIF/2i (ESC) and 4d (DIFF), mean, log2FC and trend over the peak union"),
    ("Fig3E_volcano", P("fig3/output/fig3E_volcano.source.tsv"),
     "Fig. 3E: TOBIAS BINDetect differential binding score and P value per motif"),
    ("Fig3F_profiles", P("fig3/output/fig3F_aggregate_profiles.source.tsv"),
     "Fig. 3F: flank-normalised bias-corrected signal per position (+/- 60 bp) around lost/gained motif sites"),
    ("Fig3G_heatmaps", P("fig3/output/fig3G_heatmaps.source.tsv"),
     "Fig. 3G: CxxC-CnT heatmap values as drawn over the 688 regions with changed footprints"),
    ("Fig3G_profiles", P("fig3/output/fig3G_profiles.source.tsv"),
     "Fig. 3G: average CxxC-CnT profiles (mean, SE across regions) per motif subset and condition"),
    ("Fig3H_heatmaps", P("fig3/output/fig3H_heatmaps.source.tsv"),
     "Fig. 3H: differential footprint score log2[(4d+0.01)/(LIF/2i+0.01)] per region and bin, clipped to +/- 1"),
    ("Fig3H_profiles", P("fig3/output/fig3H_profiles.source.tsv"),
     "Fig. 3H: average footprint-score profiles per motif subset and condition"),
    ("Fig3GH_row_order", P("fig3/output/fig3GH_row_order.source.tsv"),
     "Fig. 3G/H and S3C: the 688 regions in heatmap row order (bottom to top), motif group and condition means"),
    ("FigS1A_correlations", P("figS1/output/figS1A_correlation_matrix.source.tsv"),
     "Fig. S1A: Pearson correlation matrix of log2(island signal + 1) between libraries"),
    ("FigS1B_scatter", P("figS1/output/figS1B_scatter.source.tsv"),
     "Fig. S1B: log2(RPGC + 1) per CpG island for each library and the replicate means"),
    ("FigS1C_recall", P("figS1/output/figS1C_recall.source.tsv"),
     "Fig. S1C left: recall counts and percentages per RRBS reference class"),
    ("FigS1C_signal", P("figS1/output/figS1C_signal.source.tsv"),
     "Fig. S1C right: per-island CxxC, MBD2 and ATAC signal with reference class and recall status (violins show log2(x + 1))"),
    ("FigS2A_fraction", P("figS2/output/figS2A_fraction.source.tsv"),
     "Fig. S2A: percent of integrated mESC coverage within CpG islands"),
    ("FigS2B_heatmaps", P("figS2/output/figS2B_heatmaps.source.tsv"),
     "Fig. S2B: heatmap values as drawn, six tracks, regions ordered by CpG-island overlap"),
    ("FigS2B_row_order", P("figS2/output/figS2B_row_order.source.tsv"),
     "Fig. S2B: the 10,000 sampled regions in heatmap row order (bottom to top)"),
    ("FigS3A_venn", P("figS3/output/figS3A_venn_compartments.source.tsv"),
     "Fig. S3A: Euler compartment counts (CxxC peaks LIF/2i, 4d, CpG islands)"),
    ("FigS3B_boxplot", P("figS3/output/figS3B_boxplot.source.tsv"),
     "Fig. S3B: mean CxxC-CnT RPGC per region and condition, by motif group"),
    ("FigS3B_tests", P("figS3/output/figS3B_tests.source.tsv"),
     "Fig. S3B: paired two-sided t-tests per motif group"),
    ("FigS3C_heatmaps", P("figS3/output/figS3C_heatmaps.source.tsv"),
     "Fig. S3C: raw TOBIAS footprint-score heatmap values as drawn (clipped at 0.1), per motif and condition"),
    ("FigS3C_profiles", P("figS3/output/figS3C_profiles.source.tsv"),
     "Fig. S3C: average footprint-score profiles per motif subset and condition"),
]


def convert(v):
    if v == "" or v == "NA":
        return None
    try:
        return int(v)
    except ValueError:
        try:
            return float(v)
        except ValueError:
            return v


if __name__ == "__main__":
    missing = [f for _, f, _ in PANELS if not os.path.exists(f)]
    if missing:
        sys.exit("missing source tables, run the figure scripts first:\n  " + "\n  ".join(missing))
    wb = Workbook()
    readme = wb.active
    readme.title = "README"
    readme.append(["Source data for Fotouhi & Elsasser, CxxC-CUT&Tag footprinting (GEO GSE358505)"])
    readme["A1"].font = Font(bold=True)
    readme.append(["Panels 1A, 2A and 3A are IGV genome-browser screenshots (sessions in igv/) and have no table."])
    readme.append(["Heatmap sheets hold the values as drawn: rows downsampled to <= 200 blocks (block 1 = bottom), values clipped to the colour scale, columns = bin centre (bp) relative to the locus centre."])
    readme.append([])
    readme.append(["sheet", "content", "generated by"])
    for c in readme[5]:
        c.font = Font(bold=True)
    for sheet, f, desc in PANELS:
        rel = os.path.relpath(f, ROOT)
        script_dir = rel.split("/")[0]
        readme.append([sheet, desc, f"{script_dir}/ scripts -> {rel}"])
        ws = wb.create_sheet(sheet)
        with open(f) as fh:
            for i, row in enumerate(csv.reader(fh, delimiter="\t")):
                ws.append([convert(v) for v in row] if i else row)
        for c in ws[1]:
            c.font = Font(bold=True)
        ws.freeze_panes = "A2"
        print(f"{sheet:26s} {ws.max_row - 1:7d} rows x {ws.max_column:3d} cols")
    readme.column_dimensions["A"].width = 26
    readme.column_dimensions["B"].width = 110
    readme.column_dimensions["C"].width = 60
    wb.save(OUT)
    print("wrote", OUT)
