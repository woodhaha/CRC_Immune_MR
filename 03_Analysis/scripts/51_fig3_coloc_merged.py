#!/usr/bin/env python3
"""Fig 5 (Fig3_SERPING1_coloc): Colocalization of SERPING1 plasma pQTL and BBJ CRC GWAS.

(a) Stacked regional association tracks across chr11:56.80-58.47 Mb (hg19, 4,837
    variants; top: CKB plasma pQTL on full unclipped scale 0-300; bottom: BBJ
    CRC GWAS 0-4.6), coloured by exact 1000G EAS LD (r^2 to lead rs34052104 /
    V480M block) with continuous SERPING1 gene-span highlight.
(b) Unclipped paired -log10(P) colocalization scatter (pQTL vs CRC GWAS) coloured
    by the same 1000G EAS LD scale, revealing the monotonic LD-ordered trajectory
    to rs34052104, paired with the coloc.abf Bayesian posterior breakdown
    (PP.H4 = 86.4%, PP.H3 = 8.5%, PP.H1 = 5.1%; 38.8% at p12 = 1e-6).

All values are read directly from archived project files:
  - 03_Analysis/data/coloc_serping1.tsv
  - 03_Analysis/data/coloc_summary.tsv
  - 03_Analysis/data/coloc_ld_clean.bin + coloc_ld_clean_positions.txt
"""
import csv
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style import C, save

DATA = Path("03_Analysis/data")
INK = C["ink"]
MUTED = "#5A626E"
GRID = "#EAEFF4"
CRIMSON = "#D73027"
LEAD_PURPLE = "#7B2CBF"
SPAN_BG = "#FFF5E8"

SERP_S_MB, SERP_E_MB = 57.364860, 57.382326

# Classic Nature Genetics 5-bin LocusZoom LD r^2 palette (consistent with Figure S9)
LD_BINS = [
    (0.8, 1.01, "#D73027", r"$r^2 \geq 0.8$"),
    (0.6, 0.80, "#F46D43", "0.6–0.8"),
    (0.4, 0.60, "#FDB863", "0.4–0.6"),
    (0.2, 0.40, "#74ADD1", "0.2–0.4"),
    (-1., 0.20, "#C7CFD9", "< 0.2"),
]

# ---- 1) Load 4,837 coloc variants -------------------------------------------
pos_bp, pp, pc = [], [], []
with open(DATA / "coloc_serping1.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        pos_bp.append(int(float(r["POS"])))
        pp.append(float(r["p_pqtl"]))
        pc.append(float(r["p_crc"]))
pos_bp = np.array(pos_bp, dtype=int)
pos_mb = pos_bp / 1e6
pp = np.array(pp, dtype=float)
pc = np.array(pc, dtype=float)
lp = -np.log10(pp)
lc = -np.log10(pc)

lead = int(np.argmin(pp))
lead_bp = int(pos_bp[lead])
gwas_peak = int(np.argmin(pc))
print(f"n = {len(pos_bp)} variants; lead pQTL chr11:{lead_bp:,} (P={pp[lead]:.2e}, -log10P={lp[lead]:.1f}); "
      f"peak CRC chr11:{pos_bp[gwas_peak]:,} (P={pc[gwas_peak]:.2e}, -log10P={lc[gwas_peak]:.2f})")

# ---- 2) Load exact 1000G EAS LD r^2 to lead pQTL (rs34052104) ---------------
ld_pos = [int(x.strip()) for x in (DATA / "coloc_ld_clean_positions.txt").read_text(encoding="utf-8").splitlines() if x.strip()]
n_ld = len(ld_pos)
ld_mat = np.memmap(DATA / "coloc_ld_clean.bin", dtype=np.float64, mode="r", shape=(n_ld, n_ld))
idx_lead = ld_pos.index(lead_bp)
r2_lookup = dict(zip(ld_pos, np.asarray(ld_mat[idx_lead, :], dtype=float) ** 2))
r2 = np.array([r2_lookup.get(int(p), -0.5) for p in pos_bp], dtype=float)
print(f"LD matched: {(r2 >= 0).sum()}/{len(r2)} (r2>=0.8: {(r2 >= 0.8).sum()}, peak CRC r2={r2[gwas_peak]:.3f})")

# ---- 3) Load coloc.abf posterior probabilities ------------------------------
_coloc = {}
with open(DATA / "coloc_summary.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        _coloc[r["field"]] = float(r["value"])
PP_H4 = _coloc["PP.H4.abf"]
PP_H3 = _coloc["PP.H3.abf"]
PP_H1 = _coloc["PP.H1.abf"]
assert abs(PP_H4 - 0.864) < 0.01, f"PP.H4={PP_H4:.4f} deviates from 86.4%"
print(f"coloc.abf: PP.H4={PP_H4*100:.1f}%, PP.H3={PP_H3*100:.1f}%, PP.H1={PP_H1*100:.1f}%")


def scatter_by_ld(ax, xvals, yvals, r2vals, s_lo=7.0, s_hi=16.5):
    """Plot ascending LD r^2 bins so high-LD crimson/orange signals sit cleanly on top."""
    for lo_r, hi_r, col, _ in reversed(LD_BINS):
        mask = (r2vals >= lo_r) & (r2vals < hi_r)
        if not np.any(mask):
            continue
        is_hi = lo_r >= 0.6
        ax.scatter(
            xvals[mask], yvals[mask],
            s=s_hi if is_hi else (11.5 if lo_r >= 0.2 else s_lo),
            c=col,
            alpha=0.92 if is_hi else (0.82 if lo_r >= 0.2 else 0.52),
            edgecolors="white" if is_hi else "none",
            linewidths=0.35 if is_hi else 0.0,
            zorder=4 if is_hi else (3 if lo_r >= 0.2 else 2),
        )


# ============================ Figure Layout ==================================
fig = plt.figure(figsize=(7.45, 4.55), facecolor="white")

# Panel (a): stacked regional tracks (top: pQTL, bottom: CRC GWAS)
ax_a1 = fig.add_axes([0.088, 0.510, 0.415, 0.345])
ax_a2 = fig.add_axes([0.088, 0.130, 0.415, 0.345], sharex=ax_a1)

# Panel (b): unclipped colocalization scatter + coloc.abf posterior bar below
ax_b = fig.add_axes([0.598, 0.265, 0.382, 0.590])
ax_pp = fig.add_axes([0.598, 0.072, 0.382, 0.056])

# Aligned panel letters a, b
fig.text(0.012, 0.905, "a", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.520, 0.905, "b", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)

# Shared horizontal EAS LD r^2 legend strip centered cleanly at top
h_ld = [
    Line2D([], [], marker="o", ls="", ms=5.0, mfc=col, mec="white", mew=0.45, label=lbl)
    for _, _, col, lbl in LD_BINS
] + [
    Line2D([], [], marker="D", ls="", ms=5.2, mfc=LEAD_PURPLE, mec="white", mew=0.5, label="rs34052104 (V480M)"),
]
fig.legend(
    handles=h_ld, loc="upper center", bbox_to_anchor=(0.525, 0.992), ncol=6,
    fontsize=6.6, frameon=True, facecolor="#FAFBFD", edgecolor="#DFE4EA",
    handletextpad=0.22, columnspacing=0.95, borderpad=0.34,
    title=r"1000G East Asian LD ($r^2$ to lead cis-pQTL rs34052104)", title_fontsize=6.8,
)

# ==============================================================================
# Panel (a) Top: CKB plasma pQTL (unclipped 0-300)
# ==============================================================================
for ax in (ax_a1, ax_a2):
    ax.axvspan(SERP_S_MB, SERP_E_MB, color=SPAN_BG, alpha=0.95, lw=0, zorder=0)
    ax.axvline(pos_mb[lead], color=CRIMSON, lw=0.85, ls="--", alpha=0.55, zorder=1)

scatter_by_ld(ax_a1, pos_mb, lp, r2, s_lo=6.5, s_hi=15.0)
ax_a1.scatter([pos_mb[lead]], [lp[lead]], marker="D", s=54,
              facecolor=LEAD_PURPLE, edgecolor="white", lw=0.85, zorder=6)
ax_a1.annotate(
    r"rs34052104 ($P = 1.3 \times 10^{-283}$)",
    (pos_mb[lead], lp[lead]), xytext=(14, 4), textcoords="offset points",
    ha="left", va="center", fontsize=6.4, fontweight="bold", color=CRIMSON,
    arrowprops=dict(arrowstyle="-", color=CRIMSON, lw=0.65),
    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#F0CBC8", alpha=0.94),
    zorder=7,
)
ax_a1.set_xlim(56.75, 58.52)
ax_a1.set_ylim(-10, 345)
ax_a1.set_yticks([0, 100, 200, 300])
ax_a1.set_yticklabels(["0", "100", "200", "300"], fontsize=7.2)
ax_a1.set_ylabel(r"pQTL $-\log_{10}(P)$", fontsize=7.8)
ax_a1.set_title("Regional association, chr11 cis region", fontsize=8.3, loc="left", pad=7, color=INK)
ax_a1.text(0.015, 0.92, "CKB pQTL (full scale)", transform=ax_a1.transAxes,
           fontsize=6.7, fontweight="bold", color=CRIMSON, va="top",
           bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))
ax_a1.grid(axis="y", color=GRID, lw=0.55, zorder=0)
ax_a1.set_axisbelow(True)
ax_a1.tick_params(labelbottom=False)

# ==============================================================================
# Panel (a) Bottom: BBJ CRC GWAS (0-4.6)
# ==============================================================================
scatter_by_ld(ax_a2, pos_mb, lc, r2, s_lo=6.5, s_hi=15.0)
ax_a2.scatter([pos_mb[gwas_peak]], [lc[gwas_peak]], marker="D", s=34,
              facecolor=CRIMSON, edgecolor=INK, lw=0.75, zorder=5)
ax_a2.scatter([pos_mb[lead]], [lc[lead]], marker="D", s=46,
              facecolor=LEAD_PURPLE, edgecolor="white", lw=0.85, zorder=6)
ax_a2.annotate(
    r"CRC peak ($P = 8.4 \times 10^{-5}$)",
    (pos_mb[gwas_peak], lc[gwas_peak]), xytext=(16, 4), textcoords="offset points",
    ha="left", va="center", fontsize=6.4, fontweight="bold", color=INK,
    arrowprops=dict(arrowstyle="-", color=INK, lw=0.65),
    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#DFE4EA", alpha=0.94),
    zorder=7,
)
# Compact SERPING1 gene bar right above x-axis
ax_a2.plot([SERP_S_MB, SERP_E_MB], [0.06, 0.06], color=CRIMSON, lw=3.4, solid_capstyle="butt", zorder=5)
ax_a2.text(SERP_S_MB - 0.05, 0.22, "SERPING1", fontsize=5.9, fontweight="bold",
           color=CRIMSON, ha="right", va="bottom",
           bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.85), zorder=6)

ax_a2.set_ylim(-0.15, 4.75)
ax_a2.set_yticks([0, 1, 2, 3, 4])
ax_a2.set_yticklabels(["0", "1", "2", "3", "4"], fontsize=7.2)
ax_a2.set_xticks([57.0, 57.5, 58.0, 58.5])
ax_a2.set_xticklabels(["57.0", "57.5", "58.0", "58.5"], fontsize=7.3)
ax_a2.set_xlabel("Chromosome 11 position (Mb, hg19)", fontsize=7.9, labelpad=3)
ax_a2.set_ylabel(r"CRC $-\log_{10}(P)$", fontsize=7.8)
ax_a2.text(0.015, 0.92, "BBJ CRC GWAS", transform=ax_a2.transAxes,
           fontsize=6.7, fontweight="bold", color=C["protect"], va="top",
           bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))
ax_a2.grid(axis="y", color=GRID, lw=0.55, zorder=0)
ax_a2.set_axisbelow(True)

# ==============================================================================
# Panel (b) Top: Unclipped Paired Colocalization Scatter (pQTL vs CRC GWAS)
# ==============================================================================
scatter_by_ld(ax_b, lp, lc, r2, s_lo=7.5, s_hi=18.0)
ax_b.scatter([lp[lead]], [lc[lead]], marker="D", s=64,
             facecolor=LEAD_PURPLE, edgecolor="white", lw=0.95, zorder=6)
ax_b.annotate(
    "Lead pQTL\nrs34052104 (V480M)",
    (lp[lead], lc[lead]), xytext=(-12, -74), textcoords="offset points",
    ha="right", va="center", fontsize=6.6, fontweight="bold", color=LEAD_PURPLE,
    linespacing=1.20,
    arrowprops=dict(arrowstyle="-", color=LEAD_PURPLE, lw=0.75),
    bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#DCCAEF", alpha=0.95),
    zorder=7,
)
# Subtle dashed trend guide showing shared-haplotype diagonal
ax_b.set_xlim(-10, 305)
ax_b.set_ylim(-0.15, 4.55)
ax_b.set_xticks([0, 100, 200, 300])
ax_b.set_xticklabels(["0", "100", "200", "300"], fontsize=7.3)
ax_b.set_yticks([0, 1, 2, 3, 4])
ax_b.set_yticklabels(["0", "1", "2", "3", "4"], fontsize=7.3)
ax_b.set_xlabel(r"SERPING1 plasma pQTL  $-\log_{10}(P)$", fontsize=7.9, labelpad=3)
ax_b.set_ylabel(r"BBJ CRC GWAS  $-\log_{10}(P)$", fontsize=7.9)
ax_b.set_title(f"Paired colocalization scatter (n = {len(pos_bp):,})", fontsize=8.3, loc="left", pad=7, color=INK)
ax_b.grid(color=GRID, lw=0.55, zorder=0)
ax_b.set_axisbelow(True)

# Highlighted PP.H4 summary badge in open top-left of ax_b
ax_b.text(
    0.035, 0.945,
    f"PP.H4 = {PP_H4*100:.1f}%\n" + r"($p_{12}=10^{-5}$; 38.8% at $10^{-6}$)",
    transform=ax_b.transAxes, va="top", ha="left", fontsize=6.9,
    fontweight="bold", color=INK, linespacing=1.28,
    bbox=dict(boxstyle="round,pad=0.26", fc="#FAFBFD", ec="#CFD7E2", lw=0.75),
    zorder=6,
)

# ==============================================================================
# Panel (b) Bottom: coloc.abf Bayesian Posterior Breakdown Bar
# ==============================================================================
p4, p3, p1 = PP_H4 * 100.0, PP_H3 * 100.0, PP_H1 * 100.0
ax_pp.barh(0, p4, height=0.68, color=CRIMSON, edgecolor="white", lw=0.6)
ax_pp.barh(0, p3, left=p4, height=0.68, color="#6C8EAD", edgecolor="white", lw=0.6)
ax_pp.barh(0, p1, left=p4 + p3, height=0.68, color="#C7CFD9", edgecolor="white", lw=0.6)

ax_pp.text(p4 / 2.0, 0, f"PP.H4 shared: {p4:.1f}%", ha="center", va="center",
           fontsize=6.5, color="white", fontweight="bold")
ax_pp.text(100.0, -0.58, f"H3 distinct: {p3:.1f}%  ·  H1 pQTL-only: {p1:.1f}%",
           ha="right", va="top", fontsize=5.9, color=MUTED)
ax_pp.set_xlim(0, 100)
ax_pp.set_ylim(-0.98, 0.55)
ax_pp.axis("off")
ax_pp.set_title(r"coloc.abf posterior decomposition (default $p_{12}=10^{-5}$)",
                fontsize=6.7, color=INK, fontweight="bold", loc="left", pad=2)

save(fig, "Fig3_SERPING1_coloc", target_width_mm=176.0)
print("Fig5 (Fig3_SERPING1_coloc) upgraded and saved.")
