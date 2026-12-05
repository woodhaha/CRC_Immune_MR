#!/usr/bin/env python3
"""Fig 1 — study design (clean vector flowchart, journal style).

Discovery layer (exposure -> MR -> outcome -> lead) on top;
validation layer (statistical / clinical / single-cell GRN) below.
Vector output, matches plot_style.py palette.
"""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from plot_style import C, save

INK = C["ink"]
BLUE = "#4575B4"     # data (exposure / outcome)
GRAY = "#8A8A8A"     # analysis
TEAL = "#35978F"     # validation
ORANGE = C["hl"]     # lead gene highlight

def box(ax, cx, cy, w, h, text, fc, ec, fs=8.5, bold=False, tc=INK):
    ax.add_patch(FancyBboxPatch((cx - w/2, cy - h/2), w, h,
                                boxstyle="round,pad=0.06,rounding_size=0.12",
                                linewidth=1.1, facecolor=fc, edgecolor=ec, zorder=2))
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fs, color=tc,
            zorder=3, fontweight=("bold" if bold else "normal"), linespacing=1.35)

def arrow(ax, x1, y1, x2, y2, color=INK):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                                 arrowstyle="-|>", mutation_scale=13,
                                 linewidth=1.2, color=color, zorder=1,
                                 shrinkA=1, shrinkB=1))

fig, ax = plt.subplots(figsize=(7.2, 4.4))
ax.set_xlim(0, 10)
ax.set_ylim(0, 6.4)
ax.axis("off")

# ---- discovery layer -----------------------------------------------------
# exposures (left)
box(ax, 1.6, 5.4, 2.5, 1.15, "Exposure 1\nCKB plasma pQTL\n7,289 proteins (n=3,965)", "#EAF1F8", BLUE)
box(ax, 1.6, 3.4, 2.5, 1.05, "Exposure 2\neQTLGen eQTL\nwhole blood (n=31,684)", "#EAF1F8", BLUE)
# MR (center)
box(ax, 4.9, 4.4, 2.7, 1.0, "Mendelian randomization\n(+ MHC exclusion)", "#F2F2F2", GRAY)
# outcomes (right)
box(ax, 8.4, 5.4, 2.5, 1.05, "Outcome 1\nBBJ colorectal cancer\n8,305 cases", "#EAF1F8", BLUE)
box(ax, 8.4, 3.4, 2.5, 1.05, "Outcome 2\nBBJ gastric cancer\n7,921 cases", "#EAF1F8", BLUE)

# discovery arrows
arrow(ax, 2.9, 5.4, 3.5, 4.65)
arrow(ax, 2.9, 3.4, 3.5, 4.15)
arrow(ax, 6.25, 4.4, 7.1, 5.2)
arrow(ax, 6.25, 4.4, 7.1, 3.6)

# ---- lead gene -----------------------------------------------------------
box(ax, 4.9, 2.3, 3.4, 1.0, "SERPING1\n(complement C1 inhibitor)", "#FDECEA", ORANGE, bold=True, tc="#B34700")
arrow(ax, 4.9, 3.9, 4.9, 2.8)   # MR -> SERPING1 (the causal finding)

# ---- validation layer ----------------------------------------------------
box(ax, 1.7, 0.85, 2.6, 1.25, "Statistical validation\ncolocalization · Steiger\n· reverse MR", "#E6F4F2", TEAL)
box(ax, 4.9, 0.85, 3.1, 1.25, "Clinical validation\nTCGA (n=588) · GSE39582 (n=579)\nGSE14333 (n=290)", "#E6F4F2", TEAL)
box(ax, 8.3, 0.85, 2.6, 1.25, "Single-cell GRN\nCellOracle\n(STAT1 / STAT3)", "#E6F4F2", TEAL)

# SERPING1 -> validation (fan out)
arrow(ax, 4.9, 1.78, 1.7, 1.5)
arrow(ax, 4.9, 1.78, 4.9, 1.5)
arrow(ax, 4.9, 1.78, 8.3, 1.5)

# ---- section labels ------------------------------------------------------
ax.text(0.15, 6.28, "Discovery", fontsize=9, fontweight="bold", color=INK, va="center")
ax.text(0.15, 2.9, "Validation", fontsize=9, fontweight="bold", color=INK, va="center")

save(fig, "Fig1_study_design")
