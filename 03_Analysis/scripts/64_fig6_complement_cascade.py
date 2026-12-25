#!/usr/bin/env python3
"""Figure S5 (Fig 6): Complement cascade panorama in colorectal cancer.

(a) Diverging Cleveland lollipop of TCGA COAD/READ expression shift (MSI-H - MSS Dz)
    across 36 complement genes, with dot size proportional to -log10(P_MW),
    filled vs hollow significance encoding, explicit zero-median liver-restricted
    tagging, and SERPING1 rank-8 highlight.
(b) cis-pQTL instrument strength (F) vs CKB->BBJ MR significance (-log10 P)
    across 24 complement proteins, encoding MR direction (OR > 1 vs OR < 1),
    highlighting the F > 100 buffered zone (18/21 null) and key buffered landmarks.
(c) Cross-layer synthesis (18 dual-profiled complement genes): TCGA MSI-H shift
    (Dz) vs CKB plasma MR OR (95% CI), showing bulk MSI-H induction (CD55, C1QC,
    CR1) decouples from plasma genetic MR while SERPING1 stands isolated.

All data are read directly from archived project tables:
  - autoresearch/experiments/h4-complement-msi/results/complement_msi.tsv
  - 03_Analysis/data/immune_cis_pqtl_instruments_gene.tsv
  - 03_Analysis/data/mr_results.tsv
"""
import csv
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style import C, save

BASE = "03_Analysis/data"
RES = "autoresearch/experiments/h4-complement-msi/results/complement_msi.tsv"
OUT = "Fig6_complement_cascade"

COMPLEMENT_CLASS = {
    "C1QA": "Activator", "C1QB": "Activator", "C1QC": "Activator", "C1QBP": "Receptor",
    "C1R": "Activator", "C1S": "Activator", "C1RL": "Activator",
    "MBL2": "Activator", "FCN1": "Activator", "FCN2": "Activator", "FCN3": "Activator",
    "MASP1": "Activator", "MASP2": "Activator", "COLEC11": "Activator",
    "C2": "Activator", "C3": "Activator", "C4A": "Activator", "C4B": "Activator",
    "C5": "Activator", "C6": "Activator", "C7": "Activator",
    "C8A": "Activator", "C8B": "Activator", "C8G": "Activator", "C9": "Activator",
    "CFB": "Activator", "CFD": "Activator", "CFP": "Activator",
    "SERPING1": "Inhibitor",
    "CFH": "Inhibitor", "CFHR1": "Inhibitor", "CFHR2": "Inhibitor",
    "CFHR3": "Inhibitor", "CFHR4": "Inhibitor", "CFHR5": "Inhibitor",
    "CFI": "Inhibitor", "C4BPA": "Inhibitor", "C4BPB": "Inhibitor",
    "CD46": "Inhibitor", "CD55": "Inhibitor", "CD59": "Inhibitor",
    "CR1": "Inhibitor", "CR2": "Inhibitor", "VTN": "Inhibitor", "CLU": "Inhibitor",
    "C3AR1": "Receptor", "C5AR1": "Receptor", "C5AR2": "Receptor",
}

INK = C["ink"]
MUTED = "#5A626E"
GRID = "#EAEFF4"
STRIPE = "#F7F9FC"
LEAD_BG = "#FFF7EB"
CC = {"Inhibitor": C["risk"], "Activator": C["protect"], "Receptor": "#756BB1"}

# ---- Load Panel (a) data: 36 complement genes in TCGA MSI-H vs MSS ----------
msi_rows = []
with open(RES, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        msi_rows.append({
            "gene": r["gene"],
            "dz": float(r["delta_z"]),
            "p": float(r["p_mw"]),
            "cls": COMPLEMENT_CLASS[r["gene"]],
        })

# Sort highest Dz at top (y = n_tot - 1 down to 0)
msi_rows.sort(key=lambda x: (x["dz"], -x["p"]))  # ascending so top has highest dz
n_tot = len(msi_rows)
n_up = sum(1 for x in msi_rows if x["p"] < 0.05 and x["dz"] > 0)
msi_by_gene = {x["gene"]: x for x in msi_rows}

# Rank of SERPING1 among descending Dz
desc_genes = [x["gene"] for x in reversed(msi_rows)]
serp_rank = desc_genes.index("SERPING1") + 1

# ---- Load Panel (b) & (c) data: 24 complement cis-pQTL MR genes -------------
fstat = {}
with open(f"{BASE}/immune_cis_pqtl_instruments_gene.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        fstat[r["gene"]] = float(r["F"])

mr_crc = {}
with open(f"{BASE}/mr_results.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["outcome"] == "CRC":
            b = float(r["beta_mr"])
            se = float(r["se_mr"])
            mr_crc[r["gene"]] = {
                "beta": b,
                "se": se,
                "or": float(r["OR"]),
                "lo": math.exp(b - 1.96 * se),
                "hi": math.exp(b + 1.96 * se),
                "p": float(r["pval"]),
            }

pts = []
for g in sorted(COMPLEMENT_CLASS):
    if g in fstat and g in mr_crc:
        d = mr_crc[g]
        pts.append({
            "gene": g, "F": fstat[g], "cls": COMPLEMENT_CLASS[g],
            "or": d["or"], "lo": d["lo"], "hi": d["hi"], "p": d["p"],
        })

n_strong = sum(1 for x in pts if x["F"] > 100)
n_buffer = sum(1 for x in pts if x["F"] > 100 and x["p"] >= 0.05)
print(f"panel a: {n_up}/{n_tot} genes up (MSI-H enrichment, P<0.05); SERPING1 rank {serp_rank}")
print(f"panel b: {len(pts)} cascade genes plotted; F>100 = {n_strong}; buffered = {n_buffer}")

# ============================ Figure Layout ==================================
fig = plt.figure(figsize=(7.20, 7.65), facecolor="white")
ax1 = fig.add_axes([0.115, 0.075, 0.375, 0.855])
ax2 = fig.add_axes([0.585, 0.530, 0.395, 0.400])
ax3 = fig.add_axes([0.585, 0.075, 0.395, 0.355])

# Left-aligned crisp panel labels
fig.text(0.012, 0.972, "a", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.515, 0.972, "b", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.515, 0.472, "c", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)

# ==============================================================================
# Panel (a): Diverging Cleveland Lollipop (36 complement genes, TCGA MSI-H vs MSS)
# ==============================================================================
y = np.arange(n_tot, dtype=float)
zero_ys = []

for yi, row in zip(y, msi_rows):
    g, d, p, cls = row["gene"], row["dz"], row["p"], row["cls"]
    col = CC[cls]
    is_serp = (g == "SERPING1")
    is_zero = (abs(d) < 1e-9)
    sig = (p < 0.05)

    if is_serp:
        ax1.axhspan(yi - 0.47, yi + 0.47, color=LEAD_BG, lw=0, zorder=0)
        ax1.axhline(yi - 0.47, color="#F0C98D", lw=0.55, zorder=1)
        ax1.axhline(yi + 0.47, color="#F0C98D", lw=0.55, zorder=1)
    elif int(yi) % 2 == 0:
        ax1.axhspan(yi - 0.47, yi + 0.47, color=STRIPE, lw=0, zorder=0)

    if is_zero:
        zero_ys.append(yi)
        ax1.scatter(0.0, yi, marker="D", s=18, facecolor="white",
                    edgecolor=col, linewidths=0.95, zorder=4)
    else:
        ax1.plot([0.0, d], [yi, yi], color=col,
                 lw=1.85 if is_serp else (1.30 if sig else 0.95),
                 alpha=0.92 if sig else 0.45, zorder=2)
        neglogp = min(-math.log10(max(p, 1e-15)), 12.0)
        sz = 20.0 + 4.0 * neglogp
        if is_serp:
            ax1.scatter(d, yi, s=sz + 14, facecolor=col, edgecolor=INK,
                        linewidths=1.0, zorder=5)
            ax1.text(d + 0.045, yi, f"rank {serp_rank}", va="center", ha="left",
                     fontsize=6.5, fontweight="bold", color=C["risk"],
                     bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#E8B8B5", lw=0.55),
                     zorder=6)
        elif sig:
            ax1.scatter(d, yi, s=sz, facecolor=col, edgecolor="white",
                        linewidths=0.55, zorder=4)
        else:
            ax1.scatter(d, yi, s=22, facecolor="white", edgecolor=col,
                        linewidths=0.95, zorder=4)

# Bracket/callout for the 6 hepatocyte-restricted zero-median genes
if zero_ys:
    y_lo, y_hi = min(zero_ys) - 0.3, max(zero_ys) + 0.3
    ax1.plot([0.06, 0.085, 0.085, 0.06], [y_lo, y_lo, y_hi, y_hi],
             color="#B0B8C4", lw=0.75, zorder=3)
    ax1.text(0.11, (y_lo + y_hi) / 2.0,
             "zero-median\n(liver-restricted;\ntail shift only)",
             fontsize=6.2, color=MUTED, style="italic", va="center", ha="left",
             linespacing=1.22, zorder=4)

ax1.axvline(0.0, color=INK, lw=0.8, zorder=3)
ax1.set_yticks(y)
ax1.set_yticklabels([r["gene"] for r in msi_rows], fontsize=6.9, color=INK)
ax1.tick_params(axis="y", length=0, pad=3)
for tick, row in zip(ax1.get_yticklabels(), msi_rows):
    if row["gene"] == "SERPING1":
        tick.set_fontweight("bold")
        tick.set_color(C["risk"])
    elif abs(row["dz"]) < 1e-9:
        tick.set_color("#8A93A0")

ax1.set_xlim(-0.50, 0.88)
ax1.set_ylim(-0.75, n_tot - 0.15)
ax1.set_xticks([-0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8])
ax1.set_xticklabels(["-0.4", "-0.2", "0", "0.2", "0.4", "0.6", "0.8"], fontsize=7.3)
ax1.set_xlabel(r"Expression $\Delta z$ (MSI-H $-$ MSS)", fontsize=8.0, labelpad=3)
ax1.set_title("Complement cascade in MSI-H vs MSS (TCGA)", fontsize=8.4, loc="left", pad=12, color=INK)
ax1.text(0.015, 1.008, "← MSS higher", transform=ax1.transAxes, fontsize=6.3, color=MUTED, va="bottom", ha="left")
ax1.text(0.985, 1.008, "MSI-H higher →", transform=ax1.transAxes, fontsize=6.3, color=MUTED, va="bottom", ha="right")
ax1.grid(axis="x", color=GRID, lw=0.55, zorder=0)
ax1.set_axisbelow(True)

# Clean legend + summary in lower-right open space of ax1
h_a = [
    Line2D([], [], color="none", marker="o", ms=5.5, mfc=CC["Inhibitor"], mec="white", label="Inhibitor"),
    Line2D([], [], color="none", marker="o", ms=5.5, mfc=CC["Activator"], mec="white", label="Activator"),
    Line2D([], [], color="none", marker="o", ms=5.5, mfc=CC["Receptor"], mec="white", label="Receptor"),
    Line2D([], [], color="none", marker="o", ms=5.0, mfc="white", mec=MUTED, label="n.s. (P ≥ 0.05)"),
]
ax1.legend(handles=h_a, loc="lower right", bbox_to_anchor=(0.99, 0.095),
           fontsize=6.4, frameon=True, facecolor="white", edgecolor="#DFE4EA",
           framealpha=0.95, handletextpad=0.3, borderpad=0.32, labelspacing=0.22)
ax1.text(0.985, 0.012,
         f"Filled: $P < 0.05$ ({n_up}/{n_tot} up)\n"
         r"dot size $\propto -\log_{10} P$",
         transform=ax1.transAxes, fontsize=6.0, color=MUTED, va="bottom", ha="right",
         linespacing=1.22,
         bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#DFE4EA", alpha=0.94))

# ==============================================================================
# Panel (b): Instrument Strength (F) vs MR Signal (-log10 P) — Buffered Landscape
# ==============================================================================
p05_y = -math.log10(0.05)
# Soft shaded buffered region (F > 100 and P >= 0.05)
ax2.axvspan(100, 2180, ymin=0.0, ymax=(p05_y + 0.18) / (4.15 + 0.18),
            color="#F2F5FA", lw=0, zorder=0)
ax2.axhline(p05_y, color="#8A94A3", ls="--", lw=0.85, zorder=1)
ax2.axvline(100.0, color="#8A94A3", ls=":", lw=0.85, zorder=1)
ax2.text(2130, p05_y + 0.06, "P = 0.05", fontsize=6.4, color=MUTED, ha="right", va="bottom", style="italic")

# Non-overlapping label offsets for key landmarks
LANDMARK_OFFSETS = {
    "SERPING1": (-10, 4, "right"),
    "C8G": (7, 2, "left"),
    "CFHR4": (7, 2, "left"),
    "CFHR2": (-7, 6, "right"),
    "MBL2": (6, 5, "left"),
    "FCN2": (7, -1, "left"),
    "FCN3": (6, 5, "left"),
    "COLEC11": (12, 10, "left"),
    "CR2": (6, -5, "left"),
    "C1QC": (7, 3, "left"),
    "C1S": (6, 5, "left"),
    "C5": (-7, 6, "right"),
    "C7": (-7, -6, "right"),
}

for x in pts:
    g, fv, pv, orv, cls = x["gene"], x["F"], x["p"], x["or"], x["cls"]
    yv = -math.log10(pv)
    hl = (g == "SERPING1")
    mk = "^" if orv >= 1.0 else "v"
    col = CC[cls]
    ax2.scatter(fv, yv, marker=mk, c=col, s=86 if hl else (52 if pv < 0.05 else 38),
                alpha=0.94 if (hl or pv < 0.05) else 0.82,
                edgecolors=INK if hl else "white",
                linewidths=1.15 if hl else 0.55, zorder=5 if hl else 3)
    if g in LANDMARK_OFFSETS:
        dx, dy, ha = LANDMARK_OFFSETS[g]
        lbl = f"SERPING1\n(OR = {orv:.2f})" if hl else (
            f"{g} ({orv:.2f})" if pv < 0.05 else g
        )
        ax2.annotate(
            lbl, (fv, yv), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.3 if hl else (6.6 if pv < 0.05 else 5.8),
            fontweight="bold" if hl else "normal",
            color=C["risk"] if hl else (INK if pv < 0.05 else MUTED),
            ha=ha, va="center", linespacing=1.12,
            arrowprops=dict(arrowstyle="-", color="#B8C1CE", lw=0.55) if g == "COLEC11" else None,
            bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.72) if (hl or pv < 0.05) else None,
            zorder=6,
        )

ax2.set_xlim(-30, 2180)
ax2.set_ylim(-0.18, 4.15)
ax2.set_xticks([0, 500, 1000, 1500, 2000])
ax2.set_xticklabels(["0", "500", "1,000", "1,500", "2,000"], fontsize=7.3)
ax2.set_xlabel("cis-pQTL instrument strength (F)", fontsize=8.0, labelpad=3)
ax2.set_ylabel(r"$-\log_{10}(\mathrm{MR}\ P)$", fontsize=8.0)
ax2.set_title("MR signal concentrates at the gatekeeper (24 proteins)", fontsize=8.3, loc="left", pad=8, color=INK)
ax2.grid(color=GRID, lw=0.5, zorder=0)
ax2.set_axisbelow(True)

# Clean buffered zone callout + direction legend
ax2.text(0.08, 0.85,
         f"{n_buffer}/{n_strong} strong-IV genes (F > 100)\nnull — cascade buffering",
         transform=ax2.transAxes, fontsize=6.7, color=INK, va="top", ha="left",
         linespacing=1.28,
         bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CFD7E2", alpha=0.94))
h_b = [
    Line2D([], [], color="none", marker="^", ms=5.5, mfc=INK, mec="white", label="OR > 1 (risk)"),
    Line2D([], [], color="none", marker="v", ms=5.5, mfc=INK, mec="white", label="OR < 1 (prot.)"),
]
ax2.legend(handles=h_b, loc="upper right", bbox_to_anchor=(0.99, 0.72),
           fontsize=6.4, frameon=True, facecolor="white", edgecolor="#DFE4EA",
           framealpha=0.94, handletextpad=0.25, borderpad=0.3)

# ==============================================================================
# Panel (c): Cross-Layer Synthesis — MSI-H Shift (Dz) vs Plasma MR OR (18 genes)
# ==============================================================================
dual = [x for x in pts if x["gene"] in msi_by_gene]
print(f"panel c: {len(dual)} dual-profiled complement genes (TCGA MSI-H + CKB MR)")

# Subtle concordant upper-right quadrant + null band
ax3.axhspan(0.94, 1.06, color="#F4F6FA", lw=0, zorder=0)
ax3.axhline(1.0, color="#8A94A3", ls="--", lw=0.85, zorder=1)
ax3.axvline(0.0, color="#8A94A3", ls=":", lw=0.85, zorder=1)

DUAL_LABELS = {
    "SERPING1": (-10, 5, "right"),
    "CD55": (-5, -10, "right"),
    "C1QC": (-5, 8, "right"),
    "CR1": (6, -8, "left"),
    "CFI": (6, 7, "left"),
    "C8G": (-6, -2, "right"),
    "C1S": (6, -6, "left"),
    "C1R": (6, -2, "left"),
    "MBL2": (-6, 8, "right"),
    "CFHR4": (-6, -8, "right"),
}

for x in dual:
    g, orv, lo, hi, pv, cls = x["gene"], x["or"], x["lo"], x["hi"], x["p"], x["cls"]
    dzv = msi_by_gene[g]["dz"]
    hl = (g == "SERPING1")
    col = CC[cls]
    ax3.errorbar(dzv, orv, yerr=[[orv - lo], [hi - orv]], fmt="none",
                 ecolor=col if (hl or pv < 0.05) else "#B9C2CE",
                 elinewidth=1.45 if hl else (1.0 if pv < 0.05 else 0.75),
                 capsize=2.0 if hl else 0.0, alpha=0.95 if hl else 0.65, zorder=2)
    ax3.scatter(dzv, orv, s=68 if hl else (38 if pv < 0.05 else 30),
                facecolor=col, edgecolor=INK if hl else "white",
                linewidths=1.1 if hl else 0.55, zorder=5 if hl else 3)
    if g in DUAL_LABELS:
        dx, dy, ha = DUAL_LABELS[g]
        ax3.annotate(
            g, (dzv, orv), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.2 if hl else 6.3,
            fontweight="bold" if hl else "normal",
            color=C["risk"] if hl else (INK if pv < 0.05 else MUTED),
            ha=ha, va="center", zorder=6,
        )

ax3.set_xlim(-0.10, 0.78)
ax3.set_yscale("log")
ax3.set_ylim(0.76, 1.24)
ax3.set_yticks([0.80, 0.90, 1.00, 1.10, 1.20])
ax3.set_yticklabels(["0.80", "0.90", "1.00", "1.10", "1.20"], fontsize=7.3)
ax3.yaxis.set_minor_locator(plt.NullLocator())
ax3.set_xticks([0.0, 0.2, 0.4, 0.6])
ax3.set_xticklabels(["0", "0.2", "0.4", "0.6"], fontsize=7.3)
ax3.set_xlabel(r"TCGA MSI-H $-$ MSS expression $\Delta z$", fontsize=8.0, labelpad=3)
ax3.set_ylabel("CKB plasma MR OR (95% CI)", fontsize=8.0)
ax3.set_title("Cross-layer decoupling: bulk MSI-H vs plasma MR", fontsize=8.3, loc="left", pad=8, color=INK)
ax3.grid(color=GRID, lw=0.5, zorder=0)
ax3.set_axisbelow(True)
ax3.text(0.975, 0.04,
         "Strong tumour induction (CD55, C1QC, CR1)\nshows null plasma MR; only SERPING1 departs",
         transform=ax3.transAxes, fontsize=6.25, color=MUTED, style="italic",
         va="bottom", ha="right", linespacing=1.25,
         bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#DFE4EA", alpha=0.92))

save(fig, OUT, target_width_mm=176.0)
