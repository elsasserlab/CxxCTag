#!/usr/bin/env python3
"""Assemble the panel PDFs written by the fig*/ scripts into one
page per figure (A4 portrait, vector graphics preserved) and save each as
figures/FigureN.pdf and figures/FigureN.ai. The .ai files are PDF copies with
an .ai extension, not native Illustrator documents; opening in Illustrator is
unverified. Source vector content is preserved; raster layers remain raster.

Layout is a list of rows; each row is a list of (letter, panel pdf, width in
mm). Panel heights follow the panel aspect ratio; rows are stacked. If a page
overflows, the whole layout is scaled down uniformly. Entries with panel pdf
None and a fourth element (height in mm) reserve space for the IGV browser
panels (Fig. 1A, 2A, 3A), which are screenshots of the sessions in igv/.
The final figures of the paper were laid out in Illustrator from these pages.

Usage: python3 assemble_figures.py          (run after run_all.sh)
"""
import os, sys, shutil
import fitz  # PyMuPDF

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "figures")
os.makedirs(OUT, exist_ok=True)

MM = 72 / 25.4
PAGE_W, PAGE_H = 210 * MM, 297 * MM
MARGIN = 12 * MM
GAP_X, GAP_Y = 4 * MM, 6 * MM
LETTER_SIZE = 11

def P(*p): return os.path.join(ROOT, *p)

FIGURES = {
    # Panels A of Figures 1-3 are IGV screenshots (sessions in igv/) and are
    # added in Illustrator; the assembled pages leave a gap for them.
    "Figure1": [
        [("A", None, 100, 45)],
        [("B", P("fig1/output/fig1B_tripartite.pdf"), 186)],
        [("C", P("fig1/output/fig1C_alluvial_and_scatter.pdf"), 186)],
        [("D", P("fig1/output/fig1D_heatmaps_cgi.pdf"), 186)],
        [("E", P("fig1/output/fig1E_cpg_island_coverage.pdf"), 186)],
        [("F", P("fig1/output/fig1F_MAX_motif_logo.pdf"), 48),
         ("H", P("fig1/output/fig1H_scatter_max_footprint_vs_chip.pdf"), 48)],
        [("G", P("fig1/output/fig1G_heatmaps_max_motifs.pdf"), 150)],
    ],
    "Figure2": [
        [("A", None, 186, 60)],
        [("B", P("fig2/output/fig2B_venn_cxxc_atac_cgi.pdf"), 45),
         ("C", P("fig2/output/fig2C_heatmaps_cxxc_atac.pdf"), 55),
         ("D", P("fig2/output/fig2D_heatmaps_k27ac_k4me3_kdm2a_cpgdensity.pdf"), 78)],
        [("E", P("fig2/output/fig2EFG_scatter_cxxc_atac_cpgdensity.pdf"), 186)],
        [("H", P("fig2/output/fig2HI_scatter_cxxc_atac_methylation.pdf"), 125)],
    ],
    "Figure3": [
        [("A", None, 100, 60),
         ("B", P("fig3/output/fig3B_venn_cxxc_lif2i_vs_4d.pdf"), 40),
         ("E", P("fig3/output/fig3E_bindetect_volcano.pdf"), 42)],
        [("C", P("fig3/output/fig3CD_scatter_MA_cxxc_lif2i_vs_4d.pdf"), 120),
         ("G", P("fig3/output/fig3G_heatmaps_cxxc.pdf"), 62)],
        [("F", P("fig3/output/fig3F_aggregate_footprints.pdf"), 186)],
        [("H", P("fig3/output/fig3H_heatmaps_footprint_score_log2fc.pdf"), 186)],
    ],
    "FigureS1": [
        [("A", P("figS1/output/figS1A_correlation_matrix_hek293t_libraries.pdf"), 80)],
        [("B", P("figS1/output/figS1B_cxxc_replicates_and_salt_at_cgi.pdf"), 186)],
        [("C", P("figS1/output/figS1C_recall_vs_rrbs.pdf"), 186)],
    ],
    "FigureS2": [
        [("A", P("figS2/output/figS2A_fraction_coverage_in_cgi.pdf"), 65)],
        [("B", P("figS2/output/figS2B_heatmaps_ordered_by_cgi.pdf"), 186)],
    ],
    "FigureS3": [
        [("A", P("figS3/output/figS3A_venn_cxxc_lif2i_4d_cgi.pdf"), 60),
         ("B", P("figS3/output/figS3B_boxplot_cxxc_at_changed_tfbs.pdf"), 90)],
        [("C", P("figS3/output/figS3C_heatmaps_raw_footprint_scores.pdf"), 150)],
    ],
}

# extra panel letters placed inside multi-panel PDFs: (figure, letter, x_frac, y_frac of that panel)
SUBLETTERS = {
    "Figure2": [("fig2EFG", "F", 0.335, 0.0), ("fig2EFG", "G", 0.67, 0.0), ("fig2HI", "I", 0.5, 0.0)],
    "Figure3": [("fig3CD", "D", 0.5, 0.0)],
}


def assemble(name, rows):
    page_doc = fitz.open()
    page = page_doc.new_page(width=PAGE_W, height=PAGE_H)
    # measure
    placed = []
    y = MARGIN
    for row in rows:
        x = MARGIN
        row_h = 0
        for entry in row:
            letter, f, w_mm = entry[:3]
            w = w_mm * MM
            if f is None:            # placeholder for an IGV screenshot panel
                h = entry[3] * MM
            else:
                r = fitz.open(f)[0].rect
                h = w * r.height / r.width
            placed.append((letter, f, x, y, w, h))
            x += w + GAP_X
            row_h = max(row_h, h)
        y += row_h + GAP_Y
    total_h = y - GAP_Y + MARGIN
    scale = min(1.0, (PAGE_H - 2 * MARGIN) / (total_h - 2 * MARGIN))
    if scale < 1:
        print(f"  {name}: layout {total_h/MM:.0f} mm tall, scaled by {scale:.2f}")
    for letter, f, x, y, w, h in placed:
        x = MARGIN + (x - MARGIN) * scale; y = MARGIN + (y - MARGIN) * scale
        w *= scale; h *= scale
        if f is None:
            page.draw_rect(fitz.Rect(x, y, x + w, y + h), color=(0.7, 0.7, 0.7), dashes="[3 3] 0", width=0.5)
            page.insert_text((x + 3, y + h / 2), "IGV screenshot (see igv/)", fontsize=7, color=(0.5, 0.5, 0.5))
        else:
            page.show_pdf_page(fitz.Rect(x, y, x + w, y + h), fitz.open(f), 0)
        if letter:
            page.insert_text((x - 1, y + LETTER_SIZE * 0.9), letter, fontsize=LETTER_SIZE, fontname="hebo")
        for key, sub, fx, fy in SUBLETTERS.get(name, []):
            if f is not None and key in os.path.basename(f):
                page.insert_text((x + fx * w, y + fy * h + LETTER_SIZE * 0.9), sub, fontsize=LETTER_SIZE, fontname="hebo")
    page.insert_text((MARGIN, PAGE_H - MARGIN / 2), f"{name}  (assembled from CxxCTag/*/output by assemble_figures.py)",
                     fontsize=6, color=(0.5, 0.5, 0.5))
    pdf = os.path.join(OUT, name + ".pdf")
    page_doc.save(pdf, garbage=3, deflate=True)
    shutil.copyfile(pdf, os.path.join(OUT, name + ".ai"))
    print("wrote", pdf, "and .ai")


if __name__ == "__main__":
    for name, rows in FIGURES.items():
        missing = [e[1] for row in rows for e in row if e[1] is not None and not os.path.exists(e[1])]
        if missing:
            print(f"{name}: missing panels, run the figure scripts first:\n  " + "\n  ".join(missing)); continue
        assemble(name, rows)
