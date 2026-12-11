#!/usr/bin/env python3
"""Generate LaTeX tables (Table 2, Table 3) and insert into Submission_IJC.tex."""
import re

M = "04_Manuscript"

def md_to_latex_rows(md_table, ncols):
    """Convert a markdown table body to LaTeX rows. Returns list of row strings."""
    rows = []
    for line in md_table.strip().split("\n"):
        line = line.strip()
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        if all(set(c) <= set("-: ") for c in cells):  # separator row
            continue
        cells = (cells + ["—"] * ncols)[:ncols]
        # escape special chars for LaTeX
        cells = [c.replace("×10", r"$\times 10$").replace("→", r"$\rightarrow$")
                  .replace("—", "--").replace("**", "") for c in cells]
        rows.append(" & ".join(cells) + r" \\")
    return rows

# ---- Table 2 (data sources) ----
table2_rows = [
    r"China Kadoorie Biobank (CKB) proteome atlas & pQTL (SomaScan v4.1) & 7,289 proteins, n = 3,965 & East Asian (Chinese) & Exposure (pQTL) \\",
    r"eQTLGen consortium & cis-eQTL (whole blood) & n = 31,684 & European & Exposure (eQTL) \\",
    r"BioBank Japan (BBJ) CRC & GWAS & 8,305 cases / 159,386 controls & East Asian (Japanese) & Outcome \\",
    r"BioBank Japan (BBJ) gastric cancer & GWAS & 7,921 cases & East Asian (Japanese) & Outcome \\",
    r"Cross-population CRC meta-GWAS (BBJ + UKB + FinnGen) & GWAS meta & 14,886 cases & Trans-ancestry & Sensitivity \\",
    r"ProteoNexus plasma pQTL & pQTL & 33,325 & European & Sensitivity \\",
    r"TCGA COAD/READ (cBioPortal) & Expression + clinical & n = 588 & European-mixed & Clinical validation \\",
    r"GSE39582 (Affymetrix U133Plus2) & Microarray + clinical & n = 579 & European & External validation \\",
    r"GSE178341 & scRNA-seq & 370,115 cells & -- & Single-cell GRN (CellOracle) \\",
]
table2_latex = r"""\begin{table}[htbp]
\caption{Data sources and study cohorts}
\label{tab:data_sources}
\centering
\small
\begin{tabular}{@{}p{4.2cm}p{2.6cm}p{2.6cm}p{2.2cm}p{3.0cm}@{}}
\toprule
\textbf{Dataset} & \textbf{Type} & \textbf{Sample size} & \textbf{Ancestry} & \textbf{Role} \\
\midrule
""" + "\n".join(table2_rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""

# ---- Table 3 (complement cascade, 48 rows) ----
gen = open(f"{M}/_main_tables_generated.md", encoding="utf-8").read()
table3_md = gen.split("## Table 3.")[1].strip()
# extract the markdown table (after the descriptive paragraph)
mtbl = table3_md.split("| Gene |")[1]
mtbl = "| Gene |" + mtbl
rows3 = md_to_latex_rows(mtbl, 8)
table3_latex = r"""\begin{table}[htbp]
\caption{Complement cascade-wide Mendelian randomization. Cis-pQTL and cis-eQTL MR across 48 complement genes; SERPING1 is the only gene with a Bonferroni-significant MR association (Bonferroni threshold: pQTL $P < 2.08\times10^{-3}$, eQTL $P < 2.17\times10^{-3}$).}
\label{tab:complement}
\centering
\footnotesize
\begin{tabular}{@{}llllllll@{}}
\toprule
\textbf{Gene} & \textbf{Class} & \textbf{cis-pQTL F} & \textbf{pQTL OR} & \textbf{pQTL P} & \textbf{cis-eQTL F} & \textbf{eQTL OR} & \textbf{eQTL P} \\
\midrule
""" + "\n".join(rows3) + r"""
\bottomrule
\end{tabular}
\end{table}
"""

# ---- insert into .tex ----
tex = f"{M}/Submission_IJC.tex"
s = open(tex, encoding="utf-8").read()
anchor = r"\section{Tables}"
# insert after Table 1 (the evidence chain table), i.e., before \section{Figures}
anchor2 = r"\section{Figures}"
assert anchor in s and anchor2 in s
# find the end of Table 1: it ends with \end{table} before \section{Figures}
insert = table2_latex + "\n" + table3_latex + "\n"
s = s.replace("\n\\section{Figures}", "\n" + insert + "\n\\section{Figures}", 1)
open(tex, "w", encoding="utf-8").write(s)
print("inserted LaTeX Table 2 + Table 3 into Submission_IJC.tex")

# ---- add text citations in .tex ----
s = open(tex, encoding="utf-8").read()
s = s.replace("followed by clinical validation in TCGA (Fig.~1).",
              "followed by clinical validation in TCGA (Fig.~1; Table~2).", 1)
s = s.replace("whereas expression activation is cascade-wide in the immune-rich MSI-H subtype (Fig.~10).",
              "whereas expression activation is cascade-wide in the immune-rich MSI-H subtype (Fig.~10; Table~3).", 1)
open(tex, "w", encoding="utf-8").write(s)
print("added LaTeX citations")
