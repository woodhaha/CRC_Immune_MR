#!/usr/bin/env python3
"""91_fig1_study_design_eje.py

Publication-grade vector Study Design diagram (Main Figure 1) for EJE submission.
Replaces the stale pre-revision Fig1_study_design.pdf (which retained GSE39582 n=579,
GRNBoost2, and omitted proteome-wide MS adjudication, MAEEA/JCTF, GCST90255675/deconvolved EAS,
GTEx v10, CPTAC-2, GSE159216, and GSE144735).

Outputs:
  03_Analysis/figures/Fig1_study_design.pdf
  03_Analysis/figures/Fig1_study_design.png
"""
import os
import sys
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, save

INK = C["ink"]


def box(ax, x, y, w, h, title, lines, fc, ec, tc=INK, title_fs=7.6, body_fs=6.5, lw=1.0, pad=0.04):
    p = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad={pad},rounding_size=0.14",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3
    )
    ax.add_patch(p)
    cx = x + w / 2.0
    if lines:
        ty = y + h - 0.16
        ax.text(cx, ty, title, ha="center", va="top", fontsize=title_fs,
                fontweight="bold", color=tc, zorder=4)
        body = "\n".join(lines)
        by = y + (h - 0.34) / 2.0
        ax.text(cx, by, body, ha="center", va="center", fontsize=body_fs,
                color=INK, linespacing=1.30, zorder=4)
    else:
        ax.text(cx, y + h / 2.0, title, ha="center", va="center", fontsize=title_fs,
                fontweight="bold", color=tc, zorder=4)


def container(ax, x, y, w, h, label, fc, ec, lc):
    p = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.05,rounding_size=0.18",
        facecolor=fc, edgecolor=ec, linewidth=0.9, zorder=1
    )
    ax.add_patch(p)
    ax.text(x + 0.16, y + h - 0.15, label, ha="left", va="top",
            fontsize=8.0, fontweight="bold", color=lc, zorder=2)


def arrow(ax, x0, y0, x1, y1, color="#555555", lw=1.0):
    ax.annotate(
        "", xy=(x1, y1), xytext=(x0, y0),
        arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.28",
                        color=color, lw=lw, shrinkA=0, shrinkB=0),
        zorder=2
    )


def main():
    # EJE full-page width ~174 mm = 6.85 in; height ~220 mm = 8.66 in
    fig, ax = plt.subplots(figsize=(6.85, 8.65))
    ax.set_xlim(0, 10.0)
    ax.set_ylim(0, 12.6)
    ax.axis("off")

    # Palette (colorblind-safe, clean Springer editorial tones)
    BLUE_BG, BLUE_EC, BLUE_TXT = "#F4F8FC", "#B8D0E6", "#235789"
    BLUE_BOX_FC, BLUE_BOX_EC = "#EBF3FA", "#3B6E9C"

    AMB_BG, AMB_EC, AMB_TXT = "#FDF8F2", "#E6C9A8", "#9A4D0B"
    AMB_BOX_FC, AMB_BOX_EC = "#FBF0E2", "#C96A1B"

    TEAL_BG, TEAL_EC, TEAL_TXT = "#F2F9F7", "#B3D9CE", "#1B6B5A"
    TEAL_BOX_FC, TEAL_BOX_EC = "#E6F4F0", "#2A8571"

    GRAY_FC, GRAY_EC = "#F4F4F4", "#8A8A8A"

    # Main Title
    ax.text(0.15, 12.42, "Study design: East Asian proteome-wide MR, epitope audit, and compartment dissociation",
            ha="left", va="top", fontsize=9.6, fontweight="bold", color=INK)

    # =========================================================================
    # TIER 1: DISCOVERY (y = 7.45 to 12.10)
    # =========================================================================
    container(ax, 0.15, 7.45, 9.70, 4.60, "1. Discovery: East Asian cis-pQTL & cis-eQTL Mendelian randomization",
              BLUE_BG, BLUE_EC, BLUE_TXT)

    # Top row: Gene set + Exposures
    box(ax, 0.38, 10.28, 2.75, 1.32,
        "Gene sets (MHC excluded)",
        ["Immune: MSigDB C5 (1,799 genes)",
         "chr6:25.5–34.0 Mb removed",
         "Full proteome: 988 apt. (916 prot.)",
         "Full transcriptome: 13,197 genes"],
        BLUE_BOX_FC, BLUE_BOX_EC, BLUE_TXT, body_fs=6.3)

    box(ax, 3.45, 10.28, 2.95, 1.32,
        "Exposure 1 · Plasma cis-pQTL",
        ["CKB SomaScan v4.1 (EAS, n = 3,965)",
         r"7,289 proteins; lead $P < 5\times10^{-8}$, $F > 10$",
         "168 valid immune genes",
         "Binding-inclusive → MS audited"],
        BLUE_BOX_FC, BLUE_BOX_EC, BLUE_TXT, body_fs=6.3)

    box(ax, 6.72, 10.28, 2.90, 1.32,
        "Exposure 2 · Whole-blood eQTL",
        ["eQTLGen (EUR, n = 31,684; 925 valid)",
         "Ancestry-matched MAEEA (EAS, n = 2,024)",
         "JCTF coloc & SMR/HEIDI (n = 1,019)",
         "Aptamer-artifact-free primary layer"],
        BLUE_BOX_FC, BLUE_BOX_EC, BLUE_TXT, body_fs=6.3)

    # Middle bar: MR engine
    box(ax, 0.38, 8.95, 9.24, 0.96,
        "Two-sample Mendelian randomization & sensitivity framework",
        [r"Single-IV Wald ratio (full delta-method SE) · BH-FDR per layer/outcome · 3-IV distance-clumped IVW (>500 kb; $r^2 = 0.20$)",
         r"Within-ancestry coloc.abf (priors $p_{12} = 10^{-5}$ to $10^{-6}$) · diagnostic SuSiE · Steiger directionality · reverse MR (14 CRC IVs)"],
        GRAY_FC, GRAY_EC, INK, body_fs=6.4)

    # Bottom row of Tier 1: Outcomes
    box(ax, 0.38, 7.65, 4.45, 0.92,
        "Outcome 1 · Colorectal cancer (primary)",
        ["BioBank Japan (East Asian): 8,305 cases / 159,386 controls",
         "Lead immune hit: SERPING1 (pQTL FDR 0.027; eQTL BH-FDR 0.139)"],
        BLUE_BOX_FC, BLUE_BOX_EC, BLUE_TXT, body_fs=6.3)

    box(ax, 5.17, 7.65, 4.45, 0.92,
        "Outcome 2 · Gastric cancer (cross-cancer control)",
        ["BioBank Japan (East Asian): 7,921 cases",
         "SERPING1 null (pQTL P = 0.225; eQTL P = 0.220); secondary 5p13.1 PRKAA1"],
        BLUE_BOX_FC, BLUE_BOX_EC, BLUE_TXT, body_fs=6.3)

    # Arrows inside Tier 1
    arrow(ax, 1.75, 10.20, 1.75, 9.99)
    arrow(ax, 4.92, 10.20, 4.92, 9.99)
    arrow(ax, 8.17, 10.20, 8.17, 9.99)
    arrow(ax, 2.60, 8.87, 2.60, 8.65)
    arrow(ax, 7.40, 8.87, 7.40, 8.65)

    # =========================================================================
    # TIER 2: ADJUDICATION & TRANS-ANCESTRY POWER (y = 3.92 to 7.15)
    # =========================================================================
    container(ax, 0.15, 3.92, 9.70, 3.20, "2. Proteome-wide epitope adjudication, SERPING1 V480M dissection, & trans-ancestry power bounds",
              AMB_BG, AMB_EC, AMB_TXT)

    box(ax, 0.36, 4.15, 2.88, 2.52,
        "Proteome-wide MS audit",
        ["Suhre et al. (2025) ST9 gene-level:",
         "173/916 CKB proteins MS-scored",
         "45.1% (78/173) probable epitope (<0.2)",
         r"23.1% (40/173) abundance-conf. ($\geq$0.8)",
         "Nominal CRC hits (9 scored):",
         r"77.8% (7/9) <0.2 · 0% (0/9) $\geq$0.8",
         "Multi-aptamer flips: 31.0% (18/58)"],
        AMB_BOX_FC, AMB_BOX_EC, AMB_TXT, body_fs=6.2)

    box(ax, 3.56, 4.15, 2.88, 2.52,
        "SERPING1 V480M (rs4926)",
        ["Complete LD across all 4 leads",
         r"($r^2$ = 0.98–1.00 EAS; 0.96–0.99 EUR)",
         "Dual SomaScan aptamers flip sign",
         "(OR 1.101 vs 0.878); Olink flips (0.568)",
         r"MS null ($\beta = -0.022$, $P = 0.63$; Pep 0)",
         "PDB 5DU3: buried s1C (rASA 2.9%),",
         "32.0 Å to P1 Arg466; ClinVar benign"],
        AMB_BOX_FC, AMB_BOX_EC, AMB_TXT, body_fs=6.2)

    box(ax, 6.76, 4.15, 2.88, 2.52,
        "Ancestry & equivalence bounds",
        ["Pure EUR GCST90255675 (78,473 cases):",
         "Null (eQTL P = 0.302; Olink P = 0.238)",
         "94.7% pwr at OR 1.03 (rules out >1.026)",
         "Deconvolved EAS (21,731; overlaps BBJ):",
         "OR 1.034 (0.994–1.076), P = 0.101",
         "100% pwr rules out BBJ 1.115 (30.6% at 1.03)",
         "GCST009869 (23,572): null (74th pct)"],
        AMB_BOX_FC, AMB_BOX_EC, AMB_TXT, body_fs=6.1)

    # Arrow from Tier 1 to Tier 2
    arrow(ax, 5.00, 7.45, 5.00, 7.18, color=AMB_TXT, lw=1.2)

    # =========================================================================
    # TIER 3: COMPARTMENT DISSOCIATION (y = 0.25 to 3.60)
    # =========================================================================
    container(ax, 0.15, 0.25, 9.70, 3.32, "3. Compartment dissociation: blood transcription vs hepatic plasma vs tumour microenvironment",
              TEAL_BG, TEAL_EC, TEAL_TXT)

    box(ax, 0.36, 0.48, 2.88, 2.62,
        "Multi-tissue RNA-seq & MS",
        ["GTEx v10 (ENSG00000149131.17):",
         r"Whole blood (n = 800): $P = 1.4\times10^{-8}$",
         "Liver (261), Colon (478/418),",
         r"Fibroblasts (649): all null ($P \geq 0.10$)",
         "CPTAC-2 COAD MS (n = 110):",
         "Protein–mRNA r = 0.345; MSI-H higher",
         "at protein (P = 0.038), mRNA null"],
        TEAL_BOX_FC, TEAL_BOX_EC, TEAL_TXT, body_fs=6.2)

    box(ax, 3.56, 0.48, 2.88, 2.62,
        "Bulk clinical & cascade",
        ["TCGA COAD/READ (n = 588; 456 T/41 N)",
         "GSE39582 (n = 566; 562 OS, tumour-only)",
         "GSE14333 (n = 290; 226 DFS)",
         "CRLM GSE159216 (283 tumours / 171 pts)",
         "EAS: GSE71187 (52) · GSE143985 (85)",
         "GSE192667 (89) · GSE71222 (152 met.)",
         "4-cohort OS meta (HR 1.085, P = 0.20)"],
        TEAL_BOX_FC, TEAL_BOX_EC, TEAL_TXT, body_fs=6.15)

    box(ax, 6.76, 0.48, 2.88, 2.62,
        "Single-cell & GRN wiring",
        ["GSE178341 (370,115 cells; 36 paired)",
         "GSE144735 (27,414 cells; 6 patients)",
         "Stromal/myeloid-dominant (>10× epi.);",
         "T-vs-N fails replication in GSE144735",
         "CellOracle v0.20.0 (myeloid STAT1/3 KO)",
         "scikit-learn GradientBoostingRegressor",
         "(1,823 factors; stromal-dominant)"],
        TEAL_BOX_FC, TEAL_BOX_EC, TEAL_TXT, body_fs=6.15)

    # Arrow from Tier 2 to Tier 3
    arrow(ax, 5.00, 3.92, 5.00, 3.63, color=TEAL_TXT, lw=1.2)

    plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    save(fig, "Fig1_study_design")
    print("Saved updated vector Fig1_study_design.{pdf,png}")


if __name__ == "__main__":
    main()
