#!/usr/bin/env python3
"""91_fig1_study_design_eje.py

Publication-grade vector Study Design infographic (Main Figure 1) for ACS JPR.
Editorial visual hierarchy: left-aligned bulleted cohort/input metadata paired
with bold tinted Verdict Pills inside every card + inter-tier flow captions.

Outputs:
  03_Analysis/figures/Fig1_study_design.pdf
  03_Analysis/figures/Fig1_study_design.png
"""
import os
import sys
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, save

INK = C["ink"]
MUTED = "#4A5568"


def card(ax, x, y, w, h, title, bullets, fc, ec, tc, hdr_fc,
         verdict=None, pill_fc=None, pill_ec=None,
         title_fs=8.8, body_fs=7.35, verdict_fs=7.25, centered=False):
    """Modern editorial card: colored header bar + crisp bullets + optional Verdict Pill."""
    # Soft drop shadow
    ax.add_patch(FancyBboxPatch(
        (x + 0.032, y - 0.032), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.11",
        facecolor="#D6DEE6", edgecolor="none", alpha=0.45, zorder=2.4
    ))
    # Main white card body
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.11",
        facecolor=fc, edgecolor=ec, linewidth=0.85, zorder=3
    ))
    # Header bar
    hdr_h = 0.35
    ax.add_patch(FancyBboxPatch(
        (x + 0.012, y + h - hdr_h), w - 0.024, hdr_h - 0.008,
        boxstyle="round,pad=0.01,rounding_size=0.09",
        facecolor=hdr_fc, edgecolor="none", zorder=3.2
    ))
    ax.text(x + w / 2.0, y + h - hdr_h / 2.0 - 0.004, title,
            ha="center", va="center", fontsize=title_fs, fontweight="bold",
            color=tc, zorder=4)

    # Bottom verdict pill if supplied
    pill_h = (0.30 if (verdict and h < 1.1) else 0.36) if verdict else 0.0
    if verdict:
        py = y + 0.065
        ax.add_patch(FancyBboxPatch(
            (x + 0.09, py), w - 0.18, pill_h,
            boxstyle="round,pad=0.015,rounding_size=0.07",
            facecolor=pill_fc or hdr_fc, edgecolor=pill_ec or ec,
            linewidth=0.65, zorder=3.4
        ))
        ax.text(x + w / 2.0, py + pill_h / 2.0, verdict,
                ha="center", va="center", fontsize=verdict_fs, fontweight="bold",
                color=tc, zorder=4.2)

    # Body bullets (cleanly distributed in the vertical region between header & pill)
    body_top = y + h - hdr_h - 0.05
    body_bot = y + (pill_h + 0.12 if verdict else 0.05)
    n = len(bullets)
    if n == 0:
        return
    if centered:
        mid = (body_top + body_bot) / 2.0
        ax.text(x + w / 2.0, mid, "\n".join(bullets),
                ha="center", va="center", fontsize=body_fs, color=INK,
                linespacing=1.24, zorder=4)
    else:
        span = body_top - body_bot
        step = span / n
        bx_dot = x + 0.14
        bx_txt = x + 0.25
        for idx, line in enumerate(bullets):
            yy = body_top - (idx + 0.5) * step
            ax.plot([bx_dot], [yy], marker="o", ms=2.6, color=ec, mew=0, zorder=4)
            ax.text(bx_txt, yy, line, ha="left", va="center",
                    fontsize=body_fs, color=INK, zorder=4)


def container(ax, x, y, w, h, num, label, fc, ec, lc):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.04,rounding_size=0.14",
        facecolor=fc, edgecolor=ec, linewidth=0.90, zorder=1
    ))
    ax.add_patch(FancyBboxPatch(
        (x + 0.12, y + h - 0.35), 0.29, 0.25,
        boxstyle="round,pad=0.02,rounding_size=0.07",
        facecolor=lc, edgecolor="none", zorder=2.2
    ))
    ax.text(x + 0.265, y + h - 0.225, str(num), ha="center", va="center",
            fontsize=9.0, fontweight="bold", color="white", zorder=2.5)
    ax.text(x + 0.51, y + h - 0.225, label, ha="left", va="center",
            fontsize=9.5, fontweight="bold", color=lc, zorder=2.2)


def arrow(ax, x0, y0, x1, y1, color="#555555", lw=1.10):
    ax.annotate(
        "", xy=(x1, y1), xytext=(x0, y0),
        arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.25",
                        color=color, lw=lw, shrinkA=0, shrinkB=0),
        zorder=2.8
    )


def flow_tag(ax, y_mid, label, ec, tc):
    ax.text(5.22, y_mid, label, ha="left", va="center", fontsize=6.9,
            fontweight="bold", color=tc, style="italic",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=ec, lw=0.65, alpha=0.96),
            zorder=4.5)


def main():
    # Compact aspect ratio (7.20 x 7.75 in = 183 x 197 mm) fills full text width in PDF
    fig, ax = plt.subplots(figsize=(7.20, 7.75))
    ax.set_xlim(0, 10.0)
    ax.set_ylim(0, 11.45)
    ax.axis("off")

    # Muted editorial palette (colorblind-safe)
    BLUE_BG, BLUE_EC, BLUE_TXT = "#F4F8FC", "#B8D0E6", "#1B4970"
    BLUE_HDR, BLUE_BOX_EC, BLUE_PILL = "#E5EFF9", "#4A7CA8", "#EDF5FC"

    AMB_BG, AMB_EC, AMB_TXT = "#FDF8F2", "#E6C7A3", "#8F4308"
    AMB_HDR, AMB_BOX_EC, AMB_PILL = "#FAEBDA", "#C86D1F", "#FDF2E6"

    TEAL_BG, TEAL_EC, TEAL_TXT = "#F2F9F7", "#B0D7CB", "#145A4B"
    TEAL_HDR, TEAL_BOX_EC, TEAL_PILL = "#E0F2EC", "#2B8570", "#EBF7F3"

    GRAY_FC, GRAY_HDR, GRAY_EC = "#FFFFFF", "#ECEFF2", "#7B848E"

    C1, C2, C3, CW = 0.20, 3.45, 6.70, 3.10

    # =========================================================================
    # TIER 1: DISCOVERY (y = 7.02 to 11.35)
    # =========================================================================
    container(ax, 0.06, 7.02, 9.88, 4.33, 1,
              "Discovery: East Asian cis-pQTL & cis-eQTL Mendelian randomization",
              BLUE_BG, BLUE_EC, BLUE_TXT)

    card(ax, C1, 9.56, CW, 1.32,
         "Gene sets (MHC excluded)",
         ["Immune: MSigDB C5 (1,799)",
          "chr6:25.5–34.0 Mb removed",
          "Proteome: 1,069 apt. (931 prot.)",
          "Transcriptome: 13,197 genes"],
         "#FFFFFF", BLUE_BOX_EC, BLUE_TXT, BLUE_HDR, body_fs=7.35)

    card(ax, C2, 9.56, CW, 1.32,
         "Exposure 1 · Plasma cis-pQTL",
         ["CKB SomaScan v4.1 (n=3,965)",
          r"7,289 prot.; $P<5\times10^{-8}$, $F>10$",
          "168 valid immune genes",
          "Binding-inclusive → VEP/MS"],
         "#FFFFFF", BLUE_BOX_EC, BLUE_TXT, BLUE_HDR, body_fs=7.35)

    card(ax, C3, 9.56, CW, 1.32,
         "Exposure 2 · Blood cis-eQTL",
         ["eQTLGen (EUR 31,684; 925)",
          "EAS MAEEA (2,024; CBEA+JCTF)",
          "JCTF coloc & SMR (n=1,019)",
          "Reagent-free primary layer"],
         "#FFFFFF", BLUE_BOX_EC, BLUE_TXT, BLUE_HDR, body_fs=7.35)

    card(ax, C1, 8.36, 9.60, 0.90,
         "Two-sample Mendelian randomization & sensitivity framework",
         [r"Wald ratio (delta SE) · BH-FDR per layer · 3-IV clumped IVW (>500 kb; $r^2=0.20$)",
          r"Within-ancestry coloc.abf ($p_{12}=10^{-5}$–$10^{-6}$) · SuSiE · Steiger · 14-IV reverse MR"],
         GRAY_FC, GRAY_EC, INK, GRAY_HDR, body_fs=7.55, centered=True)

    card(ax, C1, 7.16, 4.68, 0.92,
         "Outcome 1 · Colorectal cancer (primary)",
         ["BioBank Japan (EAS): 8,305 cases / 159,386 controls"],
         "#FFFFFF", BLUE_BOX_EC, BLUE_TXT, BLUE_HDR,
         verdict="Lead hit: SERPING1 (pQTL FDR 0.027; eQTL 0.139)",
         pill_fc=BLUE_PILL, pill_ec=BLUE_EC, body_fs=7.40, verdict_fs=7.25, centered=True)

    card(ax, 5.12, 7.16, 4.68, 0.92,
         "Outcome 2 · Gastric cancer (negative control)",
         ["BioBank Japan (EAS): 7,921 cases"],
         "#FFFFFF", BLUE_BOX_EC, BLUE_TXT, BLUE_HDR,
         verdict="SERPING1 null (P=0.22); 5p13.1 PRKAA1 only",
         pill_fc="#F4F6F8", pill_ec="#CFD6DE", body_fs=7.40, verdict_fs=7.25, centered=True)

    arrow(ax, C1 + CW / 2, 9.50, C1 + CW / 2, 9.31, color=BLUE_BOX_EC)
    arrow(ax, C2 + CW / 2, 9.50, C2 + CW / 2, 9.31, color=BLUE_BOX_EC)
    arrow(ax, C3 + CW / 2, 9.50, C3 + CW / 2, 9.31, color=BLUE_BOX_EC)
    arrow(ax, 2.54, 8.30, 2.54, 8.13, color=BLUE_BOX_EC)
    arrow(ax, 7.46, 8.30, 7.46, 8.13, color=BLUE_BOX_EC)

    # =========================================================================
    # TIER 2: ADJUDICATION & TRANS-ANCESTRY POWER (y = 3.58 to 6.62)
    # =========================================================================
    arrow(ax, 5.00, 6.97, 5.00, 6.67, color=AMB_TXT, lw=1.45)
    flow_tag(ax, 6.82, "Instrument & ancestry adjudication", AMB_EC, AMB_TXT)

    container(ax, 0.06, 3.58, 9.88, 3.04, 2,
              "Proteome-wide VEP/MS audit, SERPING1 V480M structure & power",
              AMB_BG, AMB_EC, AMB_TXT)

    card(ax, C1, 3.74, CW, 2.40,
         "Proteome-wide VEP & MS",
         ["Ensembl VEP: 1,069 CKB apt.",
          "23.9% (256/1,069) canon. PAVs",
          "47 EAS-specific (42 prot., <1%)",
          "MSPA <0.2: PAV OR 2.24 (P=0.016)",
          "Exact-rsID (52): OR 3.83 (P=0.041)"],
         "#FFFFFF", AMB_BOX_EC, AMB_TXT, AMB_HDR,
         verdict="Flips (22/121): PAV OR 5.18 (P=9.1e-4)",
         pill_fc=AMB_PILL, pill_ec=AMB_EC, body_fs=7.15, verdict_fs=6.80)

    card(ax, C2, 3.74, CW, 2.40,
         "SERPING1 V480M structure",
         [r"Complete LD ($r^2$=0.98–1.00 EAS)",
          "Soma 1.101/0.878; Olink 0.568",
          r"LC-MS null ($\beta=-0.022$, $P=0.63$)",
          "5DU3 (WT) vs 2OAY (latent, 2.14 Å)",
          "s4B core: 8 SC ≤5 Å; +22.9 Å³; 32 Å P1"],
         "#FFFFFF", AMB_BOX_EC, AMB_TXT, AMB_HDR,
         verdict="Buried s4B V480M (epitope hypothesis)",
         pill_fc=AMB_PILL, pill_ec=AMB_EC, body_fs=7.15, verdict_fs=6.85)

    card(ax, C3, 3.74, CW, 2.40,
         "Ancestry & power bounds",
         ["Pure EUR GCST90255675 (78k):",
          "Null (eQTL 0.30; Olink 0.24)",
          "94.7% pwr OR 1.03 (<1.026)",
          "Deconvolved EAS (21.7k): P=0.10",
          "GCST009869 (23.6k): null (74%)"],
         "#FFFFFF", AMB_BOX_EC, AMB_TXT, AMB_HDR,
         verdict="EUR null · 100% pwr rules out BBJ 1.115",
         pill_fc=AMB_PILL, pill_ec=AMB_EC, body_fs=7.25, verdict_fs=6.90)

    # =========================================================================
    # TIER 3: COMPARTMENT DISSOCIATION (y = 0.12 to 3.16)
    # =========================================================================
    arrow(ax, 5.00, 3.53, 5.00, 3.21, color=TEAL_TXT, lw=1.45)
    flow_tag(ax, 3.37, "Tissue, clinical & single-cell resolution", TEAL_EC, TEAL_TXT)

    container(ax, 0.06, 0.12, 9.88, 3.04, 3,
              "Compartment dissociation: blood vs hepatic plasma vs tumor",
              TEAL_BG, TEAL_EC, TEAL_TXT)

    card(ax, C1, 0.28, CW, 2.40,
         "Multi-tissue RNA-seq & MS",
         ["GTEx v10 (ENSG00000149131):",
          r"Whole blood (800): $P=1.4\times10^{-8}$",
          "Liver (261), Colon (478/418)",
          r"Fibroblasts (649): null ($P\geq0.10$)",
          "CPTAC-2 MS (110): r=0.345, MSI ↑"],
         "#FFFFFF", TEAL_BOX_EC, TEAL_TXT, TEAL_HDR,
         verdict="Blood-only eQTL · MS MSI-H ↑ (P=0.038)",
         pill_fc=TEAL_PILL, pill_ec=TEAL_EC, body_fs=7.25, verdict_fs=6.90)

    card(ax, C2, 0.28, CW, 2.40,
         "Clinical, metastasis & PH",
         ["TCGA (566/588) · GSE39582 (562)",
          "PH ok (0.50–0.83); 14333 non-PH",
          "14333 60m RMST null (P=0.20)",
          "4-cohort OS meta (HR 1.085)",
          "8 met. (2,059); 159216/6988/28702"],
         "#FFFFFF", TEAL_BOX_EC, TEAL_TXT, TEAL_HDR,
         verdict=r"8/8 met. null ($I^2=0\%$) · liver background",
         pill_fc=TEAL_PILL, pill_ec=TEAL_EC, body_fs=7.15, verdict_fs=6.85)

    card(ax, C3, 0.28, CW, 2.40,
         "Single-cell CP10k & GRN",
         ["GSE178341 (370k; 36 paired)",
          "GSE144735 (27k; 6 patients)",
          "CP10k pseudo-bulk unifies both",
          "Stromal 23/29 & 5/5 ↓; Macro ↑",
          "Macro MMRd ↑ (0.0019) · STAT1/3"],
         "#FFFFFF", TEAL_BOX_EC, TEAL_TXT, TEAL_HDR,
         verdict=r"21/21 endo loss ($P=9.5\times10^{-7}$)",
         pill_fc=TEAL_PILL, pill_ec=TEAL_EC, body_fs=7.25, verdict_fs=6.95)

    plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    save(fig, "Fig1_study_design", target_width_mm=183.0)
    print("Saved editorial infographic Fig1_study_design.{pdf,png}")


if __name__ == "__main__":
    main()
