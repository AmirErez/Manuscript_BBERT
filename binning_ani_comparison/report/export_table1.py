#!/usr/bin/env python3
"""Export Table 1 (MAG quality comparison) as Excel, standalone PDF, SVG, and PNG."""

import os, subprocess, textwrap
import openpyxl
from openpyxl.styles import PatternFill, Font, Alignment

REPORT_DIR = "/sci/backup/ofinkel/moshea/bbert_comparison/report"

# (taxon, std_comp, std_cont, std_size, std_qual, bbert_comp, bbert_cont, bbert_size, bbert_qual, is_lq)
ROWS = [
    ("Caulobacteraceae (novel)",   "100.00", "0.02", "3.56", "HIGH",   "100.00", "0.11", "3.61", "HIGH",   False),
    ("Bradyrhizobium algeriense",  "99.32",  "2.73", "9.02", "HIGH",   "98.50",  "1.63", "9.22", "HIGH",   False),
    ("Bradyrhizobium sp036924515", "85.93",  "0.02", "6.32", "MEDIUM", "82.05",  "0.66", "6.45", "MEDIUM", False),
    ("Piscinibacter sp.",          "82.79",  "0.76", "4.28", "MEDIUM", "80.68",  "1.54", "4.34", "MEDIUM", False),
    ("Cellvibrio sp000263355",     "85.64",  "7.41", "9.36", "MEDIUM", "76.39",  "1.48", "3.90", "MEDIUM", False),
    ("Neorhizobium sp.",           "77.25",  "3.92", "4.42", "MEDIUM", "70.13",  "3.41", "3.30", "MEDIUM", False),
    ("Allorhizobium sp002855515",  "54.14",  "7.51", "3.28", "LOW",    "—",      "—",    "—",    "—",      True),
    ("Methylophilus sp. (bin 8)",  "51.26",  "7.04", "1.70", "LOW",    "—",      "—",    "—",    "—",      True),
    ("Methylophilus sp. (bin 9)",  "51.72",  "8.56", "1.54", "LOW",    "—",      "—",    "—",    "—",      True),
]

COLS = ["Taxon (GTDB-Tk)",
        "Comp. (%)", "Cont. (%)", "Size (Mbp)", "Quality",
        "Comp. (%)", "Cont. (%)", "Size (Mbp)", "Quality"]

# ---------------------------------------------------------------------------
# 1. Excel
# ---------------------------------------------------------------------------
def make_excel():
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Table 1"

    STD_FILL   = PatternFill("solid", fgColor="1565C0")
    BBERT_FILL = PatternFill("solid", fgColor="C84200")
    HDR_FONT   = Font(color="FFFFFF", bold=True, size=11)
    SUB_FILL   = PatternFill("solid", fgColor="E3F2FD")
    SUB_FONT   = Font(color="0D47A1", bold=True, size=10)
    ALT_FILL   = PatternFill("solid", fgColor="F8FAFC")
    RED_FILL   = PatternFill("solid", fgColor="FFEBEE")
    GREEN_FONT = Font(color="006050", bold=True)
    ORANGE_FONT= Font(color="D06000", bold=True)
    LOW_FONT   = Font(color="C62828", bold=True)
    RED_FONT   = Font(color="C62828")
    CENTER     = Alignment(horizontal="center", vertical="center")
    RIGHT      = Alignment(horizontal="right",  vertical="center")
    LEFT       = Alignment(horizontal="left",   vertical="center", wrap_text=True)

    # Row 1: pipeline group headers (B1:E1 = Standard, F1:I1 = BBERT)
    ws.merge_cells("B1:E1")
    ws["B1"] = "Standard Pipeline (9 MAGs)"
    ws["B1"].fill = STD_FILL; ws["B1"].font = HDR_FONT; ws["B1"].alignment = CENTER

    ws.merge_cells("F1:I1")
    ws["F1"] = "BBERT-filtered Pipeline (6 MAGs)"
    ws["F1"].fill = BBERT_FILL; ws["F1"].font = HDR_FONT; ws["F1"].alignment = CENTER

    # Row 2: column sub-headers
    for col_idx, label in enumerate(COLS, 1):
        cell = ws.cell(row=2, column=col_idx, value=label)
        cell.fill = SUB_FILL; cell.font = SUB_FONT
        cell.alignment = CENTER if col_idx > 1 else LEFT

    # Data rows (start at row 3)
    for ridx, row in enumerate(ROWS, 3):
        taxon, sc, sct, ss, sq, bc, bct, bs, bq, is_lq = row
        values = [taxon, sc, sct, ss, sq, bc, bct, bs, bq]

        row_fill = RED_FILL if is_lq else (ALT_FILL if ridx % 2 == 0 else None)

        for cidx, val in enumerate(values, 1):
            cell = ws.cell(row=ridx, column=cidx, value=val)
            cell.alignment = LEFT if cidx == 1 else RIGHT
            if row_fill:
                cell.fill = row_fill

            if is_lq:
                cell.font = LOW_FONT if cidx in (5,) else RED_FONT
            elif cidx in (5, 9):
                if val == "HIGH":   cell.font = GREEN_FONT
                elif val == "MEDIUM": cell.font = ORANGE_FONT

    # Column widths
    ws.column_dimensions["A"].width = 30
    for col in ["B", "C", "D", "F", "G", "H"]:
        ws.column_dimensions[col].width = 12
    ws.column_dimensions["E"].width = 10
    ws.column_dimensions["I"].width = 10
    ws.row_dimensions[1].height = 22
    ws.row_dimensions[2].height = 28

    path = os.path.join(REPORT_DIR, "table1_mag_quality.xlsx")
    wb.save(path)
    print(f"  Excel  → {path}")


# ---------------------------------------------------------------------------
# 2. Standalone LaTeX → PDF, then convert to SVG and PNG
# ---------------------------------------------------------------------------
STANDALONE_TEX = r"""
\documentclass[border=6pt]{standalone}
\usepackage{booktabs}
\usepackage{xcolor}
\usepackage{colortbl}
\usepackage{graphicx}
\usepackage{array}

\definecolor{tablealt}{RGB}{248, 250, 252}
\definecolor{darkgreen}{RGB}{0, 128, 96}
\definecolor{cautionorange}{RGB}{255, 140, 66}
\definecolor{criticalred}{RGB}{198, 40, 40}
\newcommand{\qualityhigh}{\textbf{\textcolor{darkgreen}{HIGH}}}
\newcommand{\qualitymedium}{\textbf{\textcolor{cautionorange}{MEDIUM}}}
\newcommand{\qualitylow}{\textbf{\textcolor{criticalred}{LOW}}}

\begin{document}
\small
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}lrrrc@{\hspace{8pt}}rrrc@{}}
\toprule
& \multicolumn{4}{c}{\textbf{Standard Pipeline (9 MAGs)}}
& \multicolumn{4}{c}{\textbf{BBERT-filtered Pipeline (6 MAGs)}} \\
\cmidrule(r){2-5}\cmidrule(l){6-9}
\textbf{Taxon (GTDB-Tk)} &
  \textbf{Comp.\ (\%)} & \textbf{Cont.\ (\%)} & \textbf{Size (Mbp)} & \textbf{Quality} &
  \textbf{Comp.\ (\%)} & \textbf{Cont.\ (\%)} & \textbf{Size (Mbp)} & \textbf{Quality} \\
\midrule
\textit{Caulobacteraceae} (novel)
  & 100.00 & 0.02 & 3.56 & \qualityhigh
  & 100.00 & 0.11 & 3.61 & \qualityhigh \\
\rowcolor{tablealt}
\textit{Bradyrhizobium algeriense}
  &  99.32 & 2.73 & 9.02 & \qualityhigh
  &  98.50 & 1.63 & 9.22 & \qualityhigh \\
\textit{Bradyrhizobium} sp036924515
  &  85.93 & 0.02 & 6.32 & \qualitymedium
  &  82.05 & 0.66 & 6.45 & \qualitymedium \\
\rowcolor{tablealt}
\textit{Piscinibacter} sp.
  &  82.79 & 0.76 & 4.28 & \qualitymedium
  &  80.68 & 1.54 & 4.34 & \qualitymedium \\
\textit{Cellvibrio} sp000263355
  &  85.64 & 7.41 & 9.36 & \qualitymedium
  &  76.39 & 1.48 & 3.90 & \qualitymedium \\
\rowcolor{tablealt}
\textit{Neorhizobium} sp.
  &  77.25 & 3.92 & 4.42 & \qualitymedium
  &  70.13 & 3.41 & 3.30 & \qualitymedium \\
\midrule
\textcolor{criticalred}{\textit{Allorhizobium} sp002855515}
  & \textcolor{criticalred}{54.14} & \textcolor{criticalred}{7.51}
  & \textcolor{criticalred}{3.28} & \qualitylow
  & \textcolor{criticalred}{---} & \textcolor{criticalred}{---}
  & \textcolor{criticalred}{---} & \\
\rowcolor{tablealt}
\textcolor{criticalred}{\textit{Methylophilus} sp.\ (bin~8)}
  & \textcolor{criticalred}{51.26} & \textcolor{criticalred}{7.04}
  & \textcolor{criticalred}{1.70} & \qualitylow
  & \textcolor{criticalred}{---} & \textcolor{criticalred}{---}
  & \textcolor{criticalred}{---} & \\
\textcolor{criticalred}{\textit{Methylophilus} sp.\ (bin~9)}
  & \textcolor{criticalred}{51.72} & \textcolor{criticalred}{8.56}
  & \textcolor{criticalred}{1.54} & \qualitylow
  & \textcolor{criticalred}{---} & \textcolor{criticalred}{---}
  & \textcolor{criticalred}{---} & \\
\bottomrule
\end{tabular}
\end{document}
"""


def make_pdf_svg_png():
    tex_path = os.path.join(REPORT_DIR, "table1_mag_quality.tex")
    pdf_path = os.path.join(REPORT_DIR, "table1_mag_quality.pdf")
    svg_path = os.path.join(REPORT_DIR, "table1_mag_quality.svg")
    png_path = os.path.join(REPORT_DIR, "table1_mag_quality.png")

    with open(tex_path, "w") as f:
        f.write(STANDALONE_TEX.lstrip())

    # Compile LaTeX → PDF (pdflatex names output after the .tex basename)
    result = subprocess.run(
        ["pdflatex", "-interaction=nonstopmode", "-output-directory", REPORT_DIR, tex_path],
        capture_output=True, text=True
    )
    if result.returncode != 0:
        print("pdflatex stderr:\n", result.stderr[-2000:])
        print("pdflatex stdout:\n", result.stdout[-2000:])
        raise RuntimeError("pdflatex failed")
    print(f"  PDF    → {pdf_path}")

    # PDF → SVG
    subprocess.run(
        ["pdftocairo", "-svg", "-f", "1", "-l", "1", pdf_path, svg_path],
        check=True
    )
    print(f"  SVG    → {svg_path}")

    # PDF → PNG at 300 DPI
    # pdftocairo -png -r 300 writes file named <stem>-1.png when given a stem without extension
    png_stem = os.path.join(REPORT_DIR, "table1_mag_quality")
    subprocess.run(
        ["pdftocairo", "-png", "-r", "300", "-f", "1", "-l", "1", pdf_path, png_stem],
        check=True
    )
    # pdftocairo adds -1 suffix when output has no extension
    generated = png_stem + "-1.png"
    if os.path.exists(generated):
        os.rename(generated, png_path)
    print(f"  PNG    → {png_path}")


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    print("Exporting Table 1 ...")
    make_excel()
    make_pdf_svg_png()
    print("Done.")
