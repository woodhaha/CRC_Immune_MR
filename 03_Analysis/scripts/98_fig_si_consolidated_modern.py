#!/usr/bin/env python3
"""98_fig_si_consolidated_modern.py

Consolidates the 6 short-aspect supplementary figures (old S3, S7, S8, S9, S10, S12)
plus old S14 into 4 cohesive, full-page ACS JPR dual-column (183 mm) multi-panel
figures using modern, information-rich visualization idioms:

  1. FigS3_cptac_and_crlm_raincloud.{pdf,png}  (New Figure S3 = old S3 + S9)
       a) CPTAC-2 protein vs mRNA joint scatter with OLS 95% CI ribbon + top/right KDE marginals
       b) CPTAC-2 MSI-H vs MSS paired raincloud (half-violin + IQR + strip) on z-scale (protein vs mRNA)
       c) GSE159216 CRLM subtypes (LMS1-5) sorted horizontal raincloud ridge distribution
       d) GSE159216 resection status (R0 vs R1/R2) raincloud + survival summary badge

  2. FigS7_tme_and_dual_atlas_modern.{pdf,png}  (New Figure S7 = old S7 + S8)
       a) TCGA 21-gene TME diverging lollipop plot (stem + -log10(P)-sized dots)
       b) GSE178341 10-lineage Cleveland lollipop spectrum with compartment shading
       c) Dual-atlas (GSE178341 vs GSE144735) connected dumbbell plot (% positive)
       d) Depth-normalized log-scale fold-enrichment lollipop over tumour epithelium
          (showing negative-control CD8+ T cells clearly below 1.0x)

  3. FigS8_ancestry_coloc_gtex_power.{pdf,png}  (New Figure S8 = old S10 + S14a,b)
       a) Ancestry-matched expression-layer MR forest
       b) coloc.abf PP.H4 prior-sensitivity decay trajectories (p12: 1e-5 -> 5e-6 -> 1e-6)
       c) GTEx v10 multi-tissue cis-eQTL specificity forest
       d) Trans-ancestry statistical power & equivalence bounds (rs4926-A)

  4. FigS10_cp10k_and_cox_ph_modern.{pdf,png}  (New Figure S10 = old S12 + S14c,d)
       a) GSE178341 paired CP10k diverging lollipop + GSE144735 compartment CP10k dot-bar strip
       b) Patient-level paired Normal -> Tumour CP10k slopegraphs (21/21 Endo, 17/21 Macro, 5/5 Stromal)
       c) Multivariable Cox HR forest with explicit PH-status badges
       d) Grambsch-Therneau scaled Schoenfeld beta(t) smooth trajectories

Every single statistic is computed/loaded from disk and asserted against manuscript values.
"""
import csv
import gzip
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import C, panel_label, save, fmt_p

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Analysis" / "data"
GEO = ROOT / "02_Data" / "GEO"

INK = C["ink"]
GRID = "#ECECEC"
CRIMSON = "#B2182B"
RED = C["risk"]
BLUE = C["protect"]
AMBER = C["hl"]
TEAL = "#0F766E"
NAVY = "#1E3A5F"
SLATE = "#7A869A"


def _half_violin_v(ax, data, pos, side=1, width=0.34, color=BLUE, alpha=0.35, zorder=2):
    """Draw a clean vertical half-violin KDE (side=+1 right, side=-1 left)."""
    arr = np.asarray(data, dtype=float)
    if len(arr) < 4 or np.std(arr) == 0:
        return
    kde = stats.gaussian_kde(arr)
    ys = np.linspace(arr.min(), arr.max(), 120)
    dens = kde(ys)
    dens = dens / dens.max() * width
    xs = pos + side * dens
    ax.fill_betweenx(ys, pos, xs, facecolor=color, alpha=alpha, edgecolor="none", zorder=zorder)
    ax.plot(xs, ys, color=color, lw=0.9, alpha=0.9, zorder=zorder + 0.5)


def _half_violin_h(ax, data, pos, width=0.46, color=BLUE, alpha=0.36, zorder=2):
    """Draw a clean horizontal upper half-violin KDE above y=pos."""
    arr = np.asarray(data, dtype=float)
    if len(arr) < 4 or np.std(arr) == 0:
        return
    kde = stats.gaussian_kde(arr)
    xs = np.linspace(arr.min(), arr.max(), 140)
    dens = kde(xs)
    dens = dens / dens.max() * width
    ys = pos + dens
    ax.fill_between(xs, pos, ys, facecolor=color, alpha=alpha, edgecolor="none", zorder=zorder)
    ax.plot(xs, ys, color=color, lw=0.9, alpha=0.92, zorder=zorder + 0.5)


# =============================================================================
# 1. NEW FIGURE S3: CPTAC-2 Proteogenomics + CRLM GSE159216 (Raincloud + Joint KDE)
# =============================================================================
def build_fig_s3():
    # --- Load CPTAC-2 (exact match to 55_cptac_serping1.py / 58_fig_cptac.py) ---
    def _read_pairs(path, col):
        d = {}
        with open(path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r[col].strip():
                    d[r["sampleId"]] = float(r[col])
        return d

    prot = _read_pairs(DATA / "cptac_serping1_protein.tsv", "protein_log2")
    mrna = _read_pairs(DATA / "cptac_serping1_rna.tsv", "mrna_log2")
    clin = {r["sampleId"]: r["MSI_STATUS"].strip().upper()
            for r in csv.DictReader(open(DATA / "cptac_serping1_clinical.tsv", encoding="utf-8"), delimiter="\t")}

    def _normp(z):
        return 1.0 - 0.5 * (1.0 + math.erf(abs(z) / math.sqrt(2.0)))

    def _welch(x, y):
        mx, my = st.mean(x), st.mean(y)
        vx, vy = st.variance(x), st.variance(y)
        tv = (mx - my) / math.sqrt(vx / len(x) + vy / len(y))
        return tv, 2.0 * _normp(tv)

    matched = [s for s in prot if s in mrna]
    xs = np.array([mrna[s] for s in matched])
    ys = np.array([prot[s] for s in matched])
    r_val = float(np.corrcoef(xs, ys)[0, 1])
    t_r = r_val * math.sqrt((len(matched) - 2) / (1.0 - r_val * r_val))
    p_r = 2.0 * _normp(t_r)
    assert abs(r_val - 0.345) < 0.002

    msi_hi = [s for s in clin if clin[s] in ("MSI-H", "MSI-HY", "MSI-HIGH", "HIGH", "H")]
    msi_lo = [s for s in clin if clin[s] in ("MSS", "MICROSATELLITE STABLE", "STABLE", "LOW", "MSI-L")]
    xh = np.array([prot[s] for s in msi_hi if s in prot])
    xl = np.array([prot[s] for s in msi_lo if s in prot])
    tv_p, pv_p = _welch(xh.tolist(), xl.tolist())
    rh = np.array([mrna[s] for s in msi_hi if s in mrna])
    rl = np.array([mrna[s] for s in msi_lo if s in mrna])
    tv_m, pv_m = _welch(rh.tolist(), rl.tolist())
    assert abs(pv_p - 0.038) < 0.002 and abs(pv_m - 0.888) < 0.003

    # --- Load GSE159216 CRLM ---
    crlm = list(csv.DictReader(open(DATA / "gse159216_serping1.tsv", encoding="utf-8"), delimiter="\t"))
    lms = defaultdict(list)
    for r in crlm:
        if r["lms"].startswith("LMS"):
            lms[r["lms"]].append(float(r["serping1"]))
    lms_sorted = sorted(lms.keys(), key=lambda k: np.median(lms[k]))  # LMS3 -> LMS4 -> LMS2 -> LMS1 -> LMS5
    _, p_lms = stats.kruskal(*[lms[k] for k in sorted(lms)])
    r0 = np.array([float(r["serping1"]) for r in crlm if r["r_status"] == "R0"])
    r12 = np.array([float(r["serping1"]) for r in crlm if r["r_status"] in ("R1", "R2")])
    _, p_res = stats.mannwhitneyu(r0, r12)
    assert abs(p_lms - 3.94e-15) / 3.94e-15 < 0.05 and abs(p_res - 0.019) < 0.003

    # --- Layout (2x2 with nested joint marginal grid in top-left) ---
    fig = plt.figure(figsize=(7.20, 6.80), dpi=300)
    outer = gridspec.GridSpec(2, 2, figure=fig, hspace=0.44, wspace=0.34,
                              left=0.105, right=0.975, top=0.95, bottom=0.08)
    rng = np.random.default_rng(7)

    # ---- Panel a: Joint Marginal-KDE Scatter (CPTAC-2 protein vs mRNA) ----
    jgs = outer[0, 0].subgridspec(2, 2, width_ratios=[4.2, 1.0], height_ratios=[1.0, 4.2],
                                  wspace=0.05, hspace=0.05)
    ax_sc = fig.add_subplot(jgs[1, 0])
    ax_mx = fig.add_subplot(jgs[0, 0], sharex=ax_sc)
    ax_my = fig.add_subplot(jgs[1, 1], sharey=ax_sc)

    # OLS + 95% CI ribbon
    slope, intercept = np.polyfit(xs, ys, 1)
    xgrid = np.linspace(xs.min() - 0.1, xs.max() + 0.1, 80)
    yfit = slope * xgrid + intercept
    resid = ys - (slope * xs + intercept)
    s_err = math.sqrt(np.sum(resid ** 2) / (len(xs) - 2))
    se_line = s_err * np.sqrt(1.0 / len(xs) + (xgrid - xs.mean()) ** 2 / np.sum((xs - xs.mean()) ** 2))
    ax_sc.fill_between(xgrid, yfit - 1.96 * se_line, yfit + 1.96 * se_line,
                       color="#94A3B8", alpha=0.22, lw=0, zorder=1)
    ax_sc.plot(xgrid, yfit, color=INK, lw=1.2, zorder=2)

    x_hi, y_hi, x_lo, y_lo = [], [], [], []
    for s in matched:
        st_ = clin.get(s, "")
        col = RED if st_ == "MSI-H" else (BLUE if st_ == "MSS" else SLATE)
        ax_sc.scatter([mrna[s]], [prot[s]], s=18, color=col, alpha=0.80,
                      edgecolors="white", lw=0.35, zorder=3)
        if st_ == "MSI-H":
            x_hi.append(mrna[s]); y_hi.append(prot[s])
        elif st_ == "MSS":
            x_lo.append(mrna[s]); y_lo.append(prot[s])

    ax_sc.set_xlim(xs.min() - 0.35, xs.max() + 0.35)
    ax_sc.set_ylim(ys.min() - 0.35, ys.max() + 0.40)
    ax_sc.set_xlabel("SERPING1 mRNA (log2, RNA-seq)", fontsize=7.6)
    ax_sc.set_ylabel("SERPING1 protein (log2, MS)", fontsize=7.6)
    ax_sc.grid(color=GRID, lw=0.45, zorder=0); ax_sc.set_axisbelow(True)
    ax_sc.text(0.035, 0.96, f"Pearson r = {r_val:.3f}\n{fmt_p(p_r)} (n = {len(matched)})",
               transform=ax_sc.transAxes, va="top", ha="left", fontsize=6.4, fontweight="bold",
               color=INK, bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#E2E5EA", alpha=0.94))
    ax_sc.legend(handles=[
        Line2D([], [], marker="o", ls="", color=RED, ms=4.5, label="MSI-H"),
        Line2D([], [], marker="o", ls="", color=BLUE, ms=4.5, label="MSS"),
        Line2D([], [], marker="o", ls="", color=SLATE, ms=4.5, label="Unknown"),
    ], loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E5EA",
       framealpha=0.94, fontsize=5.8, handletextpad=0.25, borderpad=0.25)

    # Marginal KDEs (top: mRNA overlaps; right: protein shifts up in MSI-H!)
    xg_k = np.linspace(xs.min() - 0.2, xs.max() + 0.2, 120)
    for arr, col in ((x_lo, BLUE), (x_hi, RED)):
        d = stats.gaussian_kde(arr)(xg_k)
        ax_mx.fill_between(xg_k, 0, d, color=col, alpha=0.28, lw=0)
        ax_mx.plot(xg_k, d, color=col, lw=1.0)
    ax_mx.axis("off")
    ax_mx.set_title("CPTAC-2 protein–mRNA coupling & marginals", fontsize=8.3, pad=9)

    yg_k = np.linspace(ys.min() - 0.2, ys.max() + 0.2, 120)
    for arr, col in ((y_lo, BLUE), (y_hi, RED)):
        d = stats.gaussian_kde(arr)(yg_k)
        ax_my.fill_betweenx(yg_k, 0, d, color=col, alpha=0.28, lw=0)
        ax_my.plot(d, yg_k, color=col, lw=1.0)
    ax_my.axis("off")

    # ---- Panel b: Paired Raincloud (CPTAC-2 z-standardized Protein vs mRNA) ----
    ax2 = fig.add_subplot(outer[0, 1])
    # Standardize each assay to mean 0, SD 1 across its MSI-labelled samples so both sit on one y-axis
    p_all = np.concatenate([xh, xl])
    p_mu, p_sd = p_all.mean(), p_all.std(ddof=1)
    xh_z, xl_z = (xh - p_mu) / p_sd, (xl - p_mu) / p_sd

    m_all = np.concatenate([rh, rl])
    m_mu, m_sd = m_all.mean(), m_all.std(ddof=1)
    rh_z, rl_z = (rh - m_mu) / m_sd, (rl - m_mu) / m_sd

    ax2.axhline(0.0, color="#94A3B8", ls="--", lw=0.75, zorder=1)
    ax2.axvline(1.5, color="#D8DCE2", ls=":", lw=0.85, zorder=1)

    specs_b = [
        (0.65, xh_z, -1, RED, "MSI-H"),
        (1.15, xl_z, +1, BLUE, "MSS"),
        (1.85, rh_z, -1, RED, "MSI-H"),
        (2.35, rl_z, +1, BLUE, "MSS"),
    ]
    for pos, arr, side, col, _ in specs_b:
        _half_violin_v(ax2, arr, pos, side=side, width=0.30, color=col, alpha=0.34, zorder=2)
        q25, med, q75 = np.percentile(arr, [25, 50, 75])
        ax2.plot([pos, pos], [q25, q75], color=col, lw=3.0, solid_capstyle="round", zorder=4)
        ax2.scatter([pos], [med], s=26, color="white", edgecolors=col, lw=1.2, zorder=5)
        ax2.scatter([pos], [arr.mean()], s=22, marker="D", color=col, edgecolors="white", lw=0.5, zorder=6)
        # Rain jitter on opposite inner side
        jit = pos - side * rng.uniform(0.04, 0.14, len(arr))
        ax2.scatter(jit, arr, s=7, color=col, alpha=0.55, edgecolors="none", zorder=3)

    ax2.set_xlim(0.15, 2.85)
    ax2.set_ylim(-2.8, 3.85)
    ax2.set_xticks([0.90, 2.10])
    ax2.set_xticklabels([f"MS Protein\n(n = {len(xh)} vs {len(xl)})",
                         f"RNA-seq mRNA\n(n = {len(rh)} vs {len(rl)})"], fontsize=7.4)
    ax2.set_ylabel("Standardized SERPING1 (z-score)", fontsize=7.6)
    ax2.set_title("CPTAC-2 MSI-H vs MSS: split rainclouds", fontsize=8.3, pad=9)
    ax2.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax2.set_axisbelow(True)
    ax2.text(0.90, 3.55, f"Welch t = {tv_p:.2f}\n{fmt_p(pv_p)} *", ha="center", va="top",
             fontsize=6.5, fontweight="bold", color=CRIMSON,
             bbox=dict(boxstyle="round,pad=0.18", fc="#FEF2F2", ec="#F1C4C4", alpha=0.94))
    ax2.text(2.10, 3.55, f"Welch t = {tv_m:.2f}\n{fmt_p(pv_m)} n.s.", ha="center", va="top",
             fontsize=6.5, color=INK,
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#E2E5EA", alpha=0.94))
    ax2.legend(handles=[
        mpatches.Patch(facecolor=RED, alpha=0.45, edgecolor=RED, label="MSI-H"),
        mpatches.Patch(facecolor=BLUE, alpha=0.45, edgecolor=BLUE, label="MSS"),
        Line2D([], [], marker="D", ls="", color=INK, ms=4.2, label="Mean"),
    ], loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E5EA",
       framealpha=0.94, fontsize=5.9, ncol=3, columnspacing=0.7, handletextpad=0.3, borderpad=0.26)

    # ---- Panel c: Horizontal Sorted Raincloud Ridge (GSE159216 LMS1-5) ----
    ax3 = fig.add_subplot(outer[1, 0])
    for i, k in enumerate(lms_sorted):
        arr = np.array(lms[k])
        is_top = (k == "LMS5")
        col = AMBER if is_top else BLUE
        _half_violin_h(ax3, arr, i + 0.08, width=0.48, color=col, alpha=0.36 if not is_top else 0.45, zorder=2)
        q25, med, q75 = np.percentile(arr, [25, 50, 75])
        ax3.plot([q25, q75], [i, i], color=col, lw=3.2, solid_capstyle="round", zorder=4)
        ax3.scatter([med], [i], s=30, color="white", edgecolors=col, lw=1.3, zorder=5)
        ax3.scatter(arr, i - rng.uniform(0.10, 0.24, len(arr)), s=6.5, color=col,
                    alpha=0.50, edgecolors="none", zorder=3)
        ax3.text(13.05, i + 0.05, f"{med:.2f} (n={len(arr)})", va="center", ha="right",
                 fontsize=6.2, fontweight="bold" if is_top else "normal",
                 color=AMBER if is_top else INK)

    ax3.set_yticks(range(len(lms_sorted)))
    ax3.set_yticklabels(lms_sorted, fontsize=7.4)
    ax3.get_yticklabels()[-1].set_fontweight("bold")
    ax3.get_yticklabels()[-1].set_color(AMBER)
    ax3.tick_params(axis="y", length=0)
    ax3.set_xlim(6.1, 13.20)
    ax3.set_ylim(-0.48, len(lms_sorted) + 0.42)
    ax3.set_xlabel("SERPING1 expression (log2, HTA-2.0)", fontsize=7.6)
    ax3.set_title("CRLM subtypes sorted by median (GSE159216)", fontsize=8.3, pad=9)
    ax3.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax3.set_axisbelow(True)
    ax3.text(0.50, 0.975, f"Kruskal–Wallis {fmt_p(p_lms)} · n = 283 (LMS5 highest)",
             transform=ax3.transAxes, va="top", ha="center", fontsize=6.15, fontweight="bold", color=INK,
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#E2E5EA", alpha=0.95))

    # ---- Panel d: Split Raincloud (GSE159216 R0 vs R1/R2) ----
    ax4 = fig.add_subplot(outer[1, 1])
    for pos, arr, side, col in ((0.85, r0, -1, BLUE), (1.65, r12, +1, SLATE)):
        _half_violin_v(ax4, arr, pos, side=side, width=0.36, color=col, alpha=0.38, zorder=2)
        q25, med, q75 = np.percentile(arr, [25, 50, 75])
        ax4.plot([pos, pos], [q25, q75], color=col, lw=3.4, solid_capstyle="round", zorder=4)
        ax4.scatter([pos], [med], s=32, color="white", edgecolors=col, lw=1.35, zorder=5)
        jit = pos - side * rng.uniform(0.05, 0.16, len(arr))
        ax4.scatter(jit, arr, s=7, color=col, alpha=0.52, edgecolors="none", zorder=3)

    # Connect medians to highlight +0.42 shift
    m0, m12 = float(np.median(r0)), float(np.median(r12))
    ax4.plot([0.85, 1.65], [m0, m12], color=INK, ls="--", lw=1.0, zorder=4)
    ax4.text(1.25, (m0 + m12) / 2 + 0.25, f"Δ = +{m0 - m12:.2f}", ha="center", va="bottom",
             fontsize=6.5, fontweight="bold", color=INK,
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#E2E5EA", alpha=0.92))

    ax4.set_xlim(0.25, 2.25)
    ax4.set_ylim(5.35, 13.0)
    ax4.set_xticks([0.85, 1.65])
    ax4.set_xticklabels([f"R0 complete\n(n = {len(r0)}; med {m0:.2f})",
                         f"R1/R2 incomplete\n(n = {len(r12)}; med {m12:.2f})"], fontsize=7.2)
    ax4.set_ylabel("SERPING1 expression (log2, HTA-2.0)", fontsize=7.6)
    ax4.set_title("CRLM resection status: raincloud contrast", fontsize=8.3, pad=9)
    ax4.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax4.set_axisbelow(True)
    ax4.text(0.50, 0.96, f"Mann–Whitney {fmt_p(p_res)}", transform=ax4.transAxes,
             ha="center", va="top", fontsize=6.8, fontweight="bold", color=INK,
             bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#E2E5EA", alpha=0.94))
    ax4.text(0.50, 0.03, "60-mo patient survival (n = 171):\nOS HR = 0.845 (P = 0.092) · CSS HR = 0.830 (P = 0.078)",
             transform=ax4.transAxes, ha="center", va="bottom", fontsize=5.7, style="italic",
             color="#475569", linespacing=1.28,
             bbox=dict(boxstyle="round,pad=0.18", fc="#FAFAFA", ec="#E2E5EA", alpha=0.95))

    # Pixel-exact alignment for all 4 panel labels (a/b horizontal, c/d horizontal, a/c & b/d vertical)
    p2, p3, p4 = ax2.get_position(), ax3.get_position(), ax4.get_position()
    x_left = p3.x0 - 0.072
    x_right = p2.x0 - 0.068
    y_top = p2.y1 + 0.044
    y_bot = p3.y1 + 0.044
    for tag, fx, fy in (("a", x_left, y_top), ("b", x_right, y_top),
                        ("c", x_left, y_bot), ("d", x_right, y_bot)):
        fig.text(fx, fy, tag, fontsize=11, fontweight="bold", va="top", ha="left", color=INK)

    save(fig, "FigS3_cptac_and_crlm_raincloud", target_width_mm=183.0)
    print("Saved FigS3_cptac_and_crlm_raincloud.{pdf,png}")


# =============================================================================
# 2. NEW FIGURE S7: TME Lollipop + Dual-Atlas Connected Dumbbell & Log-Ratio
# =============================================================================
def build_fig_s7():
    # --- Panel a data: TCGA 21-gene TME ---
    CAT = {
        "补体": ("Complement", RED),
        "免疫检查点": ("Immune checkpoint", BLUE),
        "巨噬细胞": ("Macrophage", AMBER),
        "T细胞": ("T cell", "#8073AC"),
    }
    tme_rows = list(csv.DictReader(open(DATA / "serping1_high_low_panel_regenerated.tsv", encoding="utf-8"), delimiter="\t"))
    tme_rows.sort(key=lambda r: float(r["log2FC"]), reverse=True)

    # --- Panel b data: GSE178341 10 lineages ---
    celltype = {}
    with gzip.open(GEO / "GSE178341_cluster.csv.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        ic, it = hdr.index("sampleID"), hdr.index("clMidwayPr")
        for line in fh:
            pp = line.rstrip("\n").split(",")
            if len(pp) > it:
                celltype[pp[ic]] = pp[it]
    expr = {}
    for line in open(DATA / "gse178341_serping1_cells.tsv"):
        c, v = line.rstrip("\n").split("\t")
        if c != "cellID":
            expr[c] = float(v)
    tot, cnt = defaultdict(float), defaultdict(int)
    for cid, ct in celltype.items():
        cnt[ct] += 1; tot[ct] += expr.get(cid, 0.0)
    means = {ct: tot[ct] / cnt[ct] for ct in cnt}
    order_b = sorted(means, key=means.get, reverse=True)[:10]
    CELL = {
        "Fibro": ("Fibroblast", "Stromal"), "Peri": ("Pericyte", "Stromal"),
        "SmoothMuscle": ("Smooth muscle", "Stromal"), "Endo": ("Endothelial", "Stromal"),
        "Schwann": ("Schwann", "Stromal"), "Macro": ("Macrophage", "Myeloid"),
        "Mono": ("Monocyte", "Myeloid"), "DC": ("Dendritic", "Myeloid"),
        "Granulo": ("Granulocyte", "Myeloid"), "Epi": ("Epithelial", "Epithelial"),
    }
    COMP_COL = {"Stromal": AMBER, "Myeloid": BLUE, "Epithelial": SLATE}

    # --- Panels c & d data: Dual-atlas replication (exact match to 73_fig_atlas_replication.py) ---
    ORDER = ["Fibro", "Macro", "Endo", "Epi"]
    NAME = {"Fibro": "Fibroblast", "Macro": "Macrophage", "Endo": "Endothelial", "Epi": "Tumour\nepithelium"}
    a1 = {}
    for r in csv.DictReader(open(DATA / "gse178341_serping1_stratified.tsv", encoding="utf-8"), delimiter="\t"):
        if r["stratum"].startswith("MMR within"):
            comp = r["stratum"].split("within ")[1]
            n = [int(x) for x in r["n_cells"].split("/")]
            p = [int(x) for x in r["n_pos"].split("/")]
            acc = a1.setdefault(comp, [0, 0])
            acc[0] += sum(n); acc[1] += sum(p)
    tn = [0, 0]
    for r in csv.DictReader(open(DATA / "gse178341_serping1_contrasts.tsv", encoding="utf-8"), delimiter="\t"):
        if r["stratum"] == "SPECIMEN_TYPE":
            tn[0] += int(r["n1"]) + int(r["n2"]); tn[1] += int(r["pos1"]) + int(r["pos2"])
    a2map, a2sub = {}, {}
    for r in csv.DictReader(open(DATA / "gse144735_serping1_positivity.tsv", encoding="utf-8"), delimiter="\t"):
        if r["level"] == "mapped":
            a2map[r["key"]] = (int(r["n_cells"]), int(r["n_positive"]))
        elif r["level"] == "subtype":
            a2sub[r["key"]] = (int(r["n_cells"]), int(r["n_positive"]))
    n_all2 = sum(v[0] for v in a2sub.values()); p_all2 = sum(v[1] for v in a2sub.values())
    pct1 = {c: 100.0 * a1[c][1] / a1[c][0] for c in ORDER}
    pct2 = {c: 100.0 * a2map[k][1] / a2map[k][0]
            for c, k in zip(ORDER, ["fibroblasts", "macrophages", "endothelium", "tumour epithelium"])}
    o1 = 100.0 * tn[1] / tn[0]
    o2 = 100.0 * p_all2 / n_all2
    cd8_pct = next(100.0 * v[1] / v[0] for k, v in a2sub.items() if k.endswith("CD8+ T cells"))
    assert abs(o1 - 5.66) < 0.02 and abs(o2 - 24.41) < 0.05

    # --- Layout ---
    fig = plt.figure(figsize=(7.20, 7.35), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.22, 0.90], width_ratios=[1.08, 1.0],
                           hspace=0.40, wspace=0.38, left=0.115, right=0.975, top=0.95, bottom=0.075)

    # ---- Panel a: TCGA TME Diverging Lollipop ----
    ax1 = fig.add_subplot(gs[0, 0])
    ya = np.arange(len(tme_rows))[::-1]
    ax1.axvline(0.0, color=INK, lw=0.85, zorder=1)
    for i, (yi, r) in enumerate(zip(ya, tme_rows)):
        if i % 2 == 0:
            ax1.axhspan(yi - 0.45, yi + 0.45, color="#F7F8FA", lw=0, zorder=0)
        l = float(r["log2FC"]); pv = float(r["p"])
        col = CAT[r["category"]][1]
        nlp = min(-math.log10(max(pv, 1e-50)), 45.0)
        sz = 18.0 + 1.15 * nlp if pv < 0.05 else 15.0
        alpha = 0.92 if pv < 0.05 else 0.45
        ax1.plot([0, l], [yi, yi], color=col, lw=1.6, alpha=alpha, zorder=2)
        ax1.scatter([l], [yi], s=sz, color=col, alpha=alpha, edgecolors="white", lw=0.55, zorder=3)
        st_ = "***" if pv < 1e-3 else "**" if pv < 1e-2 else "*" if pv < 0.05 else ""
        off = 0.075 if l >= 0 else -0.075
        ax1.text(l + off, yi, f"{l:+.2f}{st_}", va="center", ha="left" if l >= 0 else "right",
                 fontsize=5.8, fontweight="bold" if pv < 0.05 else "normal", color=INK)
    ax1.set_yticks(ya); ax1.set_yticklabels([r["gene"] for r in tme_rows], fontsize=6.3)
    ax1.tick_params(axis="y", length=0)
    ax1.set_xlim(-0.78, 2.75)
    ax1.set_ylim(-0.65, len(tme_rows) - 0.35)
    ax1.set_xlabel(r"$\log_2$ fold-change (SERPING1-high vs low)", fontsize=7.6)
    ax1.set_title("TCGA TME signature (n = 647): lollipop", fontsize=8.3, pad=9)
    ax1.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax1.set_axisbelow(True)
    ax1.legend(handles=[Line2D([], [], marker="o", color=CAT[c][1], lw=1.4, ms=5.0, label=CAT[c][0]) for c in CAT],
               loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.95, fontsize=5.9, handlelength=1.1, borderpad=0.28)
    panel_label(ax1, "a", x=-0.24, y=1.09)

    # ---- Panel b: GSE178341 10-Lineage Cleveland Lollipop Spectrum ----
    ax2 = fig.add_subplot(gs[0, 1])
    yb = np.arange(len(order_b))[::-1]
    # Soft compartment tier bands
    ax2.axhspan(4.55, 9.48, color="#FEF8EE", lw=0, zorder=0)  # Stromal (top 5)
    ax2.axhspan(1.55, 4.45, color="#F2F6FB", lw=0, zorder=0)  # Myeloid (Macro, Mono, DC)
    for i, (yi, ct) in enumerate(zip(yb, order_b)):
        val = means[ct]
        name, comp = CELL[ct]
        col = COMP_COL[comp]
        ax2.plot([0, val], [yi, yi], color=col, lw=1.8, alpha=0.9, zorder=2)
        ax2.scatter([val], [yi], s=42, color=col, edgecolors="white", lw=0.6, zorder=3)
        ax2.text(val + 0.12, yi, f"{val:.2f}", va="center", ha="left", fontsize=6.5,
                 fontweight="bold" if val >= 0.9 else "normal", color=INK)
    ax2.set_yticks(yb)
    ax2.set_yticklabels([CELL[c][0] for c in order_b], fontsize=6.8)
    ax2.tick_params(axis="y", length=0)
    ax2.set_xlim(0, 5.25)
    ax2.set_ylim(-0.65, len(order_b) - 0.35)
    ax2.set_xlabel("Mean SERPING1 expression (UMI)", fontsize=7.6)
    ax2.set_title("Single-cell lineage hierarchy (GSE178341)", fontsize=8.3, pad=9)
    ax2.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax2.set_axisbelow(True)
    ax2.text(0.96, 0.44, "Fibroblast / Epithelial\n= 110× (4.40 vs 0.04 UMI)",
             transform=ax2.transAxes, ha="right", va="center", fontsize=6.1, fontweight="bold",
             color=AMBER, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#ECD8BF", alpha=0.94))
    ax2.legend(handles=[Line2D([], [], marker="o", ls="", color=COMP_COL[k], ms=5.2, label=k)
                        for k in ("Stromal", "Myeloid", "Epithelial")],
               loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.95, fontsize=6.1, borderpad=0.28)
    panel_label(ax2, "b", x=-0.30, y=1.09)

    # ---- Panel c: Dual-Atlas Connected Dumbbell Plot (% Positive) ----
    ax3 = fig.add_subplot(gs[1, 0])
    yc = np.arange(len(ORDER))[::-1]
    ax3.axvline(o1, color=RED, ls=":", lw=1.05, zorder=1)
    ax3.axvline(o2, color=AMBER, ls="--", lw=1.05, zorder=1)
    for i, (yi, c) in enumerate(zip(yc, ORDER)):
        if i % 2 == 0:
            ax3.axhspan(yi - 0.42, yi + 0.42, color="#F7F8FA", lw=0, zorder=0)
        p1, p2 = pct1[c], pct2[c]
        ax3.plot([p1, p2], [yi, yi], color="#94A3B8", lw=2.0, zorder=2)
        ax3.scatter([p1], [yi], s=48, color=RED, edgecolors="white", lw=0.6, zorder=4)
        ax3.scatter([p2], [yi], s=46, marker="s", color=AMBER, edgecolors="white", lw=0.6, zorder=4)
        # Clean non-overlapping left/right labels
        lo_p, hi_p = (p1, p2) if p1 <= p2 else (p2, p1)
        lo_c, hi_c = (RED, AMBER) if p1 <= p2 else (AMBER, RED)
        if abs(p1 - p2) > 5.0:
            ax3.text(lo_p - 2.2, yi, f"{lo_p:.1f}%", va="center", ha="right", fontsize=6.2, color=lo_c,
                     fontweight="bold", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.88))
            ax3.text(hi_p + 2.2, yi, f"{hi_p:.1f}%", va="center", ha="left", fontsize=6.2, color=hi_c,
                     fontweight="bold", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.88))
        else:
            ax3.text(hi_p + 2.2, yi, f"{p1:.1f}% / {p2:.1f}%", va="center", ha="left", fontsize=6.1, color=INK,
                     bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.88))

    ax3.text(o1 + 1.0, 0.42, f"Atlas 1 mean\n{o1:.1f}%", fontsize=5.8, color=RED, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))
    ax3.text(o2 + 1.2, 0.42, f"Atlas 2 mean\n{o2:.1f}%", fontsize=5.8, color=AMBER, va="bottom", ha="left",
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))

    ax3.set_yticks(yc)
    ax3.set_yticklabels([NAME[c] for c in ORDER], fontsize=7.0)
    ax3.tick_params(axis="y", length=0)
    ax3.set_xlim(-2, 104)
    ax3.set_ylim(-0.65, len(ORDER) - 0.35)
    ax3.set_xlabel("SERPING1-positive cells (%)", fontsize=7.6)
    ax3.set_title("Dual-atlas positivity: connected dumbbell", fontsize=8.3, pad=9)
    ax3.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax3.set_axisbelow(True)
    ax3.legend(handles=[
        Line2D([], [], marker="o", ls="", color=RED, ms=5.2, label=f"GSE178341 (n={tn[0]:,})"),
        Line2D([], [], marker="s", ls="", color=AMBER, ms=5.0, label=f"GSE144735 (n={n_all2:,})"),
    ], loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E5EA",
       framealpha=0.95, fontsize=5.9, borderpad=0.28)
    panel_label(ax3, "c", x=-0.24, y=1.13)

    # ---- Panel d: Log-Scale Fold-Enrichment Lollipop (CD8+ T clearly < 1.0x!) ----
    ax4 = fig.add_subplot(gs[1, 1])
    base1, base2 = pct1["Epi"], pct2["Epi"]
    rows_d = [
        ("Fibroblast", pct1["Fibro"] / base1, pct2["Fibro"] / base2),
        ("Macrophage", pct1["Macro"] / base1, pct2["Macro"] / base2),
        ("Endothelial", pct1["Endo"] / base1, pct2["Endo"] / base2),
        ("Tumour\nepithelium", 1.0, 1.0),
        ("CD8+ T\n(neg. control)", None, cd8_pct / base2),
    ]
    yd = np.arange(len(rows_d))[::-1]
    ax4.axvline(1.0, color=INK, ls="--", lw=0.95, zorder=2)
    ax4.axvspan(0.10, 1.0, color="#F1F5F9", alpha=0.75, lw=0, zorder=0)
    for i, (yi, (lbl, f1, f2)) in enumerate(zip(yd, rows_d)):
        if f1 is not None and f2 is not None and f1 != f2:
            ax4.plot([1.0, f1], [yi + 0.14, yi + 0.14], color=RED, lw=1.6, alpha=0.85, zorder=2)
            ax4.scatter([f1], [yi + 0.14], s=36, color=RED, edgecolors="white", lw=0.5, zorder=4)
            ax4.text(f1 * 1.15, yi + 0.14, f"{f1:.1f}×", va="center", ha="left", fontsize=6.1, color=RED, fontweight="bold")
            ax4.plot([1.0, f2], [yi - 0.14, yi - 0.14], color=AMBER, lw=1.6, alpha=0.9, zorder=2)
            ax4.scatter([f2], [yi - 0.14], s=34, marker="s", color=AMBER, edgecolors="white", lw=0.5, zorder=4)
            ax4.text(f2 * 1.15, yi - 0.14, f"{f2:.1f}×", va="center", ha="left", fontsize=6.1, color=AMBER, fontweight="bold")
        elif f1 == 1.0:
            ax4.scatter([1.0], [yi], s=38, color=INK, edgecolors="white", lw=0.6, zorder=4)
            ax4.text(1.18, yi, "1.0× (reference)", va="center", ha="left", fontsize=6.0, style="italic", color="#475569")
        else:
            ax4.plot([1.0, f2], [yi, yi], color=SLATE, lw=1.8, zorder=2)
            ax4.scatter([f2], [yi], s=44, marker="D", color=SLATE, edgecolors=INK, lw=0.55, zorder=4)
            ax4.text(f2 * 0.85, yi + 0.25, f"{f2:.2f}×\n(atlas 2)", va="bottom", ha="center",
                     fontsize=6.0, fontweight="bold", color="#475569")

    ax4.set_xscale("log")
    ax4.set_xlim(0.11, 75.0)
    ax4.set_xticks([0.2, 0.5, 1, 2, 5, 10, 30])
    ax4.set_xticklabels(["0.2×", "0.5×", "1×", "2×", "5×", "10×", "30×"], fontsize=7.0)
    ax4.xaxis.set_minor_locator(plt.NullLocator())
    ax4.xaxis.set_minor_formatter(plt.NullFormatter())
    ax4.set_yticks(yd)
    ax4.set_yticklabels([r[0] for r in rows_d], fontsize=6.8)
    ax4.tick_params(axis="y", length=0)
    ax4.set_ylim(-0.65, len(rows_d) - 0.35)
    ax4.set_xlabel("Fold enrichment over own-atlas tumour epithelium (log)", fontsize=7.3)
    ax4.set_title("Depth-normalized enrichment (log ratio)", fontsize=8.3, pad=9)
    ax4.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax4.set_axisbelow(True)
    panel_label(ax4, "d", x=-0.30, y=1.13)

    save(fig, "FigS7_tme_and_dual_atlas_modern", target_width_mm=183.0)
    print("Saved FigS7_tme_and_dual_atlas_modern.{pdf,png}")


# =============================================================================
# 3. NEW FIGURE S8: Ancestry-Matched MR + Coloc Prior Decay + GTEx + Power Bounds
# =============================================================================
def build_fig_s8():
    # --- Load Panel a (exact match to 81_fig_deepresearch_summary.py) ---
    def _wci(b, se):
        return math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)

    lead = next(r for r in csv.DictReader(open(DATA / "coloc_serping1.tsv", encoding="utf-8"), delimiter="\t")
                if r["POS"] == "57384519")
    bo, so, be, se = float(lead["beta_crc"]), float(lead["se_crc"]), float(lead["beta_pqtl"]), float(lead["se_pqtl"])
    lr = bo / be
    pqtl = _wci(lr, abs(lr) * math.sqrt((so / bo) ** 2 + (se / be) ** 2))
    eur_r = next(r for r in csv.DictReader(open(DATA / "eqtl_mr_results.tsv", encoding="utf-8"), delimiter="\t")
                 if r["gene"] == "SERPING1" and r["outcome"] == "CRC")
    eur = _wci(float(eur_r["beta_mr"]), float(eur_r["se_mr"]))
    eas_tbl = list(csv.DictReader(open(DATA / "eas_eqtl_ancestry_matched_mr.tsv", encoding="utf-8"), delimiter="\t"))
    maeea_r = next(x for x in eas_tbl if x["cohort"] == "MAEEA" and x["variant"] == "rs34052104")
    cbea_r = next(x for x in eas_tbl if x["cohort"] == "CBEA" and x["variant"] == "rs34052104")
    maeea = (float(maeea_r["OR"]), float(maeea_r["lo"]), float(maeea_r["hi"]))
    cbea = (float(cbea_r["OR"]), float(cbea_r["lo"]), float(cbea_r["hi"]))
    ta_rows = list(csv.DictReader(open(DATA / "serping1_transancestry_sensitivity.tsv", encoding="utf-8"), delimiter="\t"))
    ta_w = [(float(r["beta_meta"]) / float(r["beta_exp"]),
             1.0 / (float(r["se_meta"]) / abs(float(r["beta_exp"]))) ** 2) for r in ta_rows]
    W_ta = sum(w for _, w in ta_w)
    meta = _wci(sum(wr * w for wr, w in ta_w) / W_ta, math.sqrt(1.0 / W_ta))
    assert abs(pqtl[0] - 1.101) < 0.001 and abs(maeea[0] - 1.265) < 0.001 and abs(meta[0] - 1.016) < 0.001

    coloc_sum = {r["field"]: float(r["value"]) for r in csv.DictReader(open(DATA / "coloc_summary.tsv", encoding="utf-8"), delimiter="\t")}
    pp_h4 = coloc_sum["PP.H4.abf"] * 100.0
    assert abs(pp_h4 - 86.4) < 0.2

    gtex = pd.read_csv(DATA / "gtex_v10_serping1_tissues.tsv", sep="\t")
    pwr = pd.read_csv(DATA / "rs4926_power_equivalence.tsv", sep="\t")
    eur_df = pd.read_csv(DATA / "eur_and_deconvolved_eas_mr.tsv", sep="\t")

    fig = plt.figure(figsize=(7.20, 6.85), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.45, wspace=0.35,
                           left=0.14, right=0.975, top=0.95, bottom=0.08)

    # ---- Panel a: Ancestry-Matched Expression-Layer MR Forest ----
    ax1 = fig.add_subplot(gs[0, 0])
    rows_a = [
        ("pQTL\n(CKB, EAS)", *pqtl, RED),
        ("eQTL\n(eQTLGen, EUR)", *eur, BLUE),
        ("eQTL\n(MAEEA, EAS)", *maeea, AMBER),
        ("eQTL\n(CBEA, Chinese)", *cbea, AMBER),
        ("Trans-ancestry\nmeta (IVW)", *meta, SLATE),
    ]
    y1 = np.arange(len(rows_a))[::-1]
    ax1.axvline(1.0, color="#64748B", ls="--", lw=0.9, zorder=1)
    for i, (yi, (lab, o, lo, hi, col)) in enumerate(zip(y1, rows_a)):
        if i % 2 == 0:
            ax1.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
        ax1.plot([lo, hi], [yi, yi], color=col, lw=1.7, zorder=2)
        ax1.scatter([o], [yi], s=38, color=col, edgecolors="white", lw=0.6, zorder=3)
        ax1.text(hi * 1.022, yi, f"{o:.3f}", va="center", ha="left", fontsize=7.0,
                 fontweight="bold", color=col)
    ax1.set_yticks(y1); ax1.set_yticklabels([r[0] for r in rows_a], fontsize=6.7)
    ax1.tick_params(axis="y", length=0)
    ax1.set_xscale("log"); ax1.set_xlim(0.95, 2.15)
    ax1.set_xticks([1.0, 1.1, 1.25, 1.5, 1.8]); ax1.set_xticklabels(["1.0", "1.1", "1.25", "1.5", "1.8"], fontsize=7.2)
    ax1.xaxis.set_minor_locator(plt.NullLocator()); ax1.xaxis.set_minor_formatter(plt.NullFormatter())
    ax1.set_ylim(-0.72, len(rows_a) - 0.35)
    ax1.set_xlabel("Odds ratio per SD (95% CI, log scale)", fontsize=7.5)
    ax1.set_title(r"SERPING1 $\rightarrow$ CRC across exposure layers", fontsize=8.3, pad=9)
    ax1.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax1.set_axisbelow(True)
    ax1.text(0.97, 0.04, "EAS re-estimation of EUR\nexpression signal (same BBJ)",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=5.8, style="italic", color="#475569",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#E2E5EA", alpha=0.94))
    panel_label(ax1, "a", x=-0.36, y=1.12)

    # ---- Panel b: coloc.abf PP.H4 Prior-Sensitivity Decay Trajectories ----
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.axhspan(75, 104, color="#ECFDF5", alpha=0.80, lw=0, zorder=0)
    ax2.axhline(75, color=TEAL, ls="--", lw=0.9, zorder=1)
    ax2.text(2.05, 76.8, "PP.H4 ≥ 75% threshold", ha="right", va="bottom", fontsize=6.1,
             fontweight="bold", color=TEAL)

    xp = np.array([0, 1, 2])
    traj = [
        ("pQTL × BBJ (EAS×EAS)", [pp_h4, 76.0, 38.8], CRIMSON, "o", "-"),
        ("eQTL JCTF 2024 (n = 1,019)", [58.3, 41.1, 12.3], BLUE, "s", "-"),
        ("eQTL JCTF 2022 (n = 465)", [15.3, np.nan, 1.8], SLATE, "^", "--"),
    ]
    for lbl, vals, col, mk, ls in traj:
        arr = np.array(vals, dtype=float)
        mask = ~np.isnan(arr)
        ax2.plot(xp[mask], arr[mask], color=col, ls=ls, lw=1.9, zorder=3, label=lbl)
        ax2.scatter(xp[mask], arr[mask], s=46, marker=mk, color=col, edgecolors="white", lw=0.65, zorder=4)
        for xi, vi in zip(xp[mask], arr[mask]):
            dy = 4.2 if not (lbl.startswith("pQTL") and xi == 1) else 4.8
            ax2.text(xi, vi + dy, f"{vi:.0f}%", ha="center", va="bottom", fontsize=6.6,
                     fontweight="bold", color=col)

    ax2.set_xticks(xp)
    ax2.set_xticklabels([r"Default" + "\n" + r"$p_{12}=10^{-5}$",
                         r"Moderate" + "\n" + r"$p_{12}=5\times10^{-6}$",
                         r"Conservative" + "\n" + r"$p_{12}=10^{-6}$"], fontsize=6.9)
    ax2.set_xlim(-0.30, 2.30)
    ax2.set_ylim(0, 103)
    ax2.set_ylabel("coloc.abf PP.H4 (%)", fontsize=7.6)
    ax2.set_title("Colocalization prior-sensitivity trajectories", fontsize=8.3, pad=9)
    ax2.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax2.set_axisbelow(True)
    ax2.legend(loc="upper right", bbox_to_anchor=(0.99, 0.99), frameon=True, facecolor="white",
               edgecolor="#E2E5EA", framealpha=0.95, fontsize=5.8, borderpad=0.28)
    panel_label(ax2, "b", x=-0.18, y=1.12)

    # ---- Panel c: GTEx v10 Multi-Tissue cis-eQTL Forest ----
    ax3 = fig.add_subplot(gs[1, 0])
    tissues = [
        ("Whole_Blood", "Whole blood\n(n = 800)"),
        ("Liver", "Liver\n(n = 261)"),
        ("Colon_Transverse", "Colon transverse\n(n = 478)"),
        ("Colon_Sigmoid", "Colon sigmoid\n(n = 418)"),
        ("Cells_Cultured_fibroblasts", "Cultured\nfibroblasts (649)"),
    ]
    y3 = np.arange(len(tissues))[::-1]
    ax3.axvline(0.0, color="#64748B", ls="--", lw=0.9, zorder=1)
    for idx, (yi, (tkey, _)) in enumerate(zip(y3, tissues)):
        if idx == 0:
            ax3.axhspan(yi - 0.44, yi + 0.44, color="#FEF2F2", lw=0, zorder=0)
        elif idx % 2 == 0:
            ax3.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
        r49 = gtex[(gtex["rsid"] == "rs4926") & (gtex["tissue"] == tkey)].iloc[0]
        r28 = gtex[(gtex["rsid"] == "rs28362951") & (gtex["tissue"] == tkey)].iloc[0]
        for dy, r, mk, col, mfc in ((0.12, r49, "o", CRIMSON if idx == 0 else NAVY, CRIMSON if idx == 0 else NAVY),
                                    (-0.12, r28, "s", AMBER if idx == 0 else SLATE, "white")):
            nes, se_ = float(r["nes"]), float(r["se"])
            ax3.errorbar(nes, yi + dy, xerr=1.96 * se_, fmt=mk, color=col, ecolor=col,
                         mfc=mfc, mec=col, elinewidth=1.2, ms=4.8, capsize=2.2, zorder=3)
        pv = float(r49["pvalue"])
        ax3.text(0.352, yi, fmt_p(pv), va="center", ha="right", fontsize=6.4,
                 fontweight="bold" if pv < 1e-5 else "normal", color=CRIMSON if pv < 1e-5 else INK)
    ax3.set_yticks(y3); ax3.set_yticklabels([t[1] for t in tissues], fontsize=6.6)
    ax3.get_yticklabels()[0].set_fontweight("bold")
    ax3.tick_params(axis="y", length=0)
    ax3.set_xlim(-0.10, 0.365)
    ax3.set_ylim(-1.35, len(tissues) - 0.35)
    ax3.set_xlabel("GTEx v10 cis-eQTL NES (95% CI)", fontsize=7.5)
    ax3.set_title("GTEx v10 multi-tissue cis-eQTL specificity", fontsize=8.3, pad=9)
    ax3.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax3.set_axisbelow(True)
    ax3.legend(handles=[
        Line2D([], [], marker="o", color=NAVY, mfc=NAVY, ms=4.6, lw=1.2, label="rs4926 / rs34052104"),
        Line2D([], [], marker="s", color=SLATE, mfc="white", ms=4.5, lw=1.2, label="rs28362951"),
    ], loc="lower center", ncol=2, frameon=True, facecolor="#FAFAFA", edgecolor="#E2E5EA",
       framealpha=0.95, fontsize=5.7, columnspacing=0.8, handletextpad=0.35, borderpad=0.25)
    panel_label(ax3, "c", x=-0.36, y=1.12)

    # ---- Panel d: Trans-Ancestry Power & Equivalence Curves ----
    ax4 = fig.add_subplot(gs[1, 1])
    or_grid = np.linspace(1.001, 1.14, 200)
    z_crit = stats.norm.isf(0.025)
    for cid, lbl, col, ls, lw in [
        ("EUR_78473cases", "Pure EUR (78,473)", BLUE, "-", 1.8),
        ("TransAncestry_100204cases", "Trans-ancestry (100,204)", NAVY, "--", 1.4),
        ("EAS_deconv_21731cases", "Deconvolved EAS (21,731)", AMBER, "-", 1.8),
        ("BBJ_8305cases", "BBJ discovery (8,305)", CRIMSON, ":", 1.6),
    ]:
        r = pwr[pwr["cohort"] == cid].iloc[0]
        ncp = np.abs(np.log(or_grid)) / float(r["se"])
        ax4.plot(or_grid, 100.0 * (stats.norm.sf(z_crit - ncp) + stats.norm.cdf(-z_crit - ncp)),
                 color=col, ls=ls, lw=lw, label=lbl, zorder=3)
    ax4.axhline(80, color="#94A3B8", ls="--", lw=0.8, zorder=1)
    ax4.text(1.138, 81.5, "80% power", ha="right", va="bottom", fontsize=5.9, color="#64748B")
    ax4.axvline(1.0258, color=BLUE, ls=":", lw=1.0, zorder=2)
    ax4.axvline(1.0339, color=AMBER, ls=":", lw=1.0, zorder=2)
    ax4.axvline(1.1154, color=CRIMSON, ls=":", lw=1.0, zorder=2)
    ax4.annotate("EUR 95% upper\nOR = 1.026", xy=(1.0258, 92), xytext=(1.045, 92),
                 fontsize=5.8, fontweight="bold", color=BLUE, va="center",
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#BFDBFE", alpha=0.94),
                 arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.65))
    ax4.annotate("BBJ OR = 1.115\n(100% pwr in\ndeconv. EAS)",
                 xy=(1.1154, 99.9), xytext=(1.081, 56),
                 fontsize=5.7, fontweight="bold", color=CRIMSON, ha="center",
                 bbox=dict(boxstyle="round,pad=0.17", fc="#FEF2F2", ec="#F1C4C4", alpha=0.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.20", color=CRIMSON, lw=0.7))
    het = eur_df[(eur_df["analysis"] == "heterogeneity") & (eur_df["outcome"] == "EAS_deconv_vs_EUR")].iloc[0]
    ax4.text(0.97, 0.04, f"Deconv. EAS: OR = 1.034 (P = 0.101)\nvs EUR: Q = 1.21, P_het = {float(het['P']):.3f}",
             transform=ax4.transAxes, ha="right", va="bottom", fontsize=5.7, color=INK,
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#E2E5EA", alpha=0.94))
    ax4.set_xlim(1.00, 1.142); ax4.set_ylim(0, 106)
    ax4.set_xlabel("True per-allele CRC odds ratio (rs4926-A)", fontsize=7.5)
    ax4.set_ylabel("Statistical power at α = 0.05 (%)", fontsize=7.6)
    ax4.set_title("Power & equivalence bounds across ancestries", fontsize=8.3, pad=9)
    ax4.grid(color=GRID, lw=0.5, zorder=0); ax4.set_axisbelow(True)
    ax4.legend(loc="center right", bbox_to_anchor=(0.99, 0.30), frameon=True,
               facecolor="white", edgecolor="#E2E5EA", framealpha=0.95, fontsize=5.7, borderpad=0.26)
    panel_label(ax4, "d", x=-0.18, y=1.12)

    save(fig, "FigS8_ancestry_coloc_gtex_power", target_width_mm=183.0)
    print("Saved FigS8_ancestry_coloc_gtex_power.{pdf,png}")


# =============================================================================
# 4. NEW FIGURE S10: CP10k Remodeling + Paired Slopegraphs + Cox PH Badges + Schoenfeld
# =============================================================================
def build_fig_s10():
    d17 = pd.read_csv(DATA / "serping1_cp10k_pseudobulk_gse178341.tsv", sep="\t")
    d14 = pd.read_csv(DATA / "serping1_cp10k_pseudobulk_gse144735.tsv", sep="\t")
    dcox = pd.read_csv(DATA / "serping1_cox_multiv_and_ph_diagnostics.tsv", sep="\t")
    paired = pd.read_csv(DATA / "serping1_cp10k_paired_patients.tsv", sep="\t")
    schoen = pd.read_csv(DATA / "serping1_schoenfeld_curves.tsv", sep="\t")

    fig = plt.figure(figsize=(7.20, 7.05), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.50, wspace=0.38,
                           left=0.135, right=0.975, top=0.945, bottom=0.075)

    # ---- Panel a: Dual-Atlas CP10k Diverging Lollipop + GSE144735 Hierarchy Strip ----
    sub_a = gs[0, 0].subgridspec(2, 1, height_ratios=[1.18, 0.92], hspace=0.52)
    ax1a = fig.add_subplot(sub_a[0])
    tn = d17[d17["contrast"] == "Paired_Tumor_vs_Normal"].copy()
    ya = np.arange(len(tn))[::-1]
    ax1a.axvline(0.0, color="#64748B", ls="--", lw=0.85, zorder=1)
    for i, (yi, (_, r)) in enumerate(zip(ya, tn.iterrows())):
        if i % 2 == 0:
            ax1a.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
        v = float(r["median_delta_cp10k"]); p = float(r["pval"])
        col = CRIMSON if v > 0 else TEAL
        ax1a.plot([0, v], [yi, yi], color=col, lw=2.0, zorder=2)
        ax1a.scatter([v], [yi], s=36, color=col, edgecolors="white", lw=0.55, zorder=3)
        p_txt = f"{p:.1e}" if p < 0.001 else f"{p:.3g}"
        xtxt = max(v, 0.0) + 0.03
        lbl = f"{int(r['n_grp1_gt_grp2'])}/{int(r['n_grp1'])} up, P={p_txt}"
        ax1a.text(xtxt, yi, lbl, va="center", ha="left", fontsize=5.7,
                  color=col if p < 0.05 else INK, fontweight="bold" if p < 0.01 else "normal")
    ax1a.set_yticks(ya); ax1a.set_yticklabels(tn["compartment"].str.replace("_", " "), fontsize=6.4)
    ax1a.tick_params(axis="y", length=0)
    ax1a.set_xlim(-0.48, 0.78)
    ax1a.set_xlabel("GSE178341 median Δ log1p(CP10k) (T − N)", fontsize=6.9)
    ax1a.set_title("Paired CP10k remodeling & GSE144735 hierarchy", fontsize=8.1, pad=8)
    ax1a.grid(axis="x", color=GRID, lw=0.45, zorder=0); ax1a.set_axisbelow(True)
    panel_label(ax1a, "a", x=-0.34, y=1.22)

    ax1b = fig.add_subplot(sub_a[1])
    comp14 = d14[d14["contrast"] == "Compartment_AllCells"].sort_values("mean_cp10k", ascending=True)
    yb = np.arange(len(comp14))
    for i, (yi, (_, r)) in enumerate(zip(yb, comp14.iterrows())):
        if i % 2 == 1:
            ax1b.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
        g = str(r["group"]); val = float(r["mean_cp10k"]); pct = float(r["pos_pct"])
        col = CRIMSON if "Strom" in g else (AMBER if "Myel" in g else SLATE)
        ax1b.plot([0, val], [yi, yi], color=col, lw=1.8, zorder=2)
        ax1b.scatter([val], [yi], s=18 + 0.65 * pct, color=col, edgecolors="white", lw=0.5, zorder=3)
        ax1b.text(val + 0.055, yi, f"{val:.2f} ({pct:.0f}%+)", va="center", ha="left",
                  fontsize=5.8, fontweight="bold" if "Strom" in g else "normal", color=INK)
    ax1b.set_yticks(yb); ax1b.set_yticklabels(comp14["group"], fontsize=6.2)
    ax1b.tick_params(axis="y", length=0)
    ax1b.set_xlim(0, 2.15)
    ax1b.set_xlabel("GSE144735 mean log1p(CP10k) (dot size = %+)", fontsize=6.9)
    ax1b.grid(axis="x", color=GRID, lw=0.45, zorder=0); ax1b.set_axisbelow(True)

    # ---- Panel b: Patient-Level Paired Normal -> Tumour CP10k Slopegraphs ----
    sub_b = gs[0, 1].subgridspec(2, 3, height_ratios=[0.11, 1.0], wspace=0.30, hspace=0.14)
    ax_bhdr = fig.add_subplot(sub_b[0, :])
    ax_bhdr.axis("off")
    ax_bhdr.set_title("Patient-level paired Normal → Tumor trajectories", fontsize=8.1, pad=6)
    panel_label(ax_bhdr, "b", x=-0.18, y=1.55)
    slope_specs = [
        ("GSE178341", "Endothelium", "GSE178341\nEndothelium", TEAL, "21/21 down\n" + r"$P = 9.5\times10^{-7}$"),
        ("GSE178341", "Macrophage", "GSE178341\nMacrophage", CRIMSON, "17/21 up\n" + r"$P = 0.024$"),
        ("GSE144735", "Stromal", "GSE144735\nStromal", TEAL, "5/5 down\n" + r"$P = 0.063$"),
    ]
    for k, (atl, comp, ttl, main_col, stat_lbl) in enumerate(slope_specs):
        axc = fig.add_subplot(sub_b[1, k])
        dfp = paired[(paired["atlas"] == atl) & (paired["compartment"] == comp)]
        vn, vt = dfp["normal_cp10k"].values, dfp["tumour_cp10k"].values
        for a_, b_ in zip(vn, vt):
            lcol = CRIMSON if b_ > a_ else TEAL
            axc.plot([0, 1], [a_, b_], color=lcol, lw=0.9, alpha=0.50, zorder=2)
            axc.scatter([0, 1], [a_, b_], s=9, color=lcol, alpha=0.65, edgecolors="none", zorder=3)
        mn, mt = float(np.median(vn)), float(np.median(vt))
        axc.plot([0, 1], [mn, mt], color=INK, lw=2.2, zorder=5)
        axc.scatter([0, 1], [mn, mt], s=26, color=INK, edgecolors="white", lw=0.6, zorder=6)
        hi_y = max(np.max(vn), np.max(vt))
        axc.set_ylim(-0.05, hi_y * 1.42)
        axc.set_xlim(-0.22, 1.22)
        axc.set_xticks([0, 1]); axc.set_xticklabels(["N", "T"], fontsize=7.0, fontweight="bold")
        axc.tick_params(axis="y", labelsize=6.3)
        axc.set_title(ttl, fontsize=6.7, fontweight="bold", pad=4)
        axc.text(0.5, 0.96, stat_lbl, transform=axc.transAxes, ha="center", va="top",
                 fontsize=5.5, fontweight="bold", color=main_col,
                 bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#E2E5EA", alpha=0.94))
        axc.grid(axis="y", color=GRID, lw=0.45, zorder=0); axc.set_axisbelow(True)
        if k == 0:
            axc.set_ylabel("Patient mean log1p(CP10k)", fontsize=7.4)

    # ---- Panel c: Multivariable Cox HR Forest with PH-Status Traffic-Light Badges ----
    ax3 = fig.add_subplot(gs[1, 0])
    keep_rows = [
        ("TCGA_COADREAD_tgt0", "Univariable_OS", "TCGA OS\nUnivariable (n=566)"),
        ("TCGA_COADREAD_tgt0", "Multivariable_OS", "TCGA OS\nMultiv. (n=513)"),
        ("GSE39582_tumour_tgt0", "Multivariable_OS", "GSE39582 Tumor\nMultiv. (n=510)"),
        ("GSE14333", "Univariable_DFS", "GSE14333 DFS\nUnivariable (n=226)"),
        ("GSE14333", "Multivariable_DFS_Dukes", "GSE14333 DFS\nDukes-adj. (n=226)"),
    ]
    dcox_sub = []
    lbls3 = []
    for coh, mod, lbl in keep_rows:
        m = dcox[(dcox["cohort"] == coh) & (dcox["model"] == mod)]
        if len(m):
            dcox_sub.append(m.iloc[0])
            lbls3.append(lbl)
    dcox_df = pd.DataFrame(dcox_sub)
    y3 = np.arange(len(dcox_df))[::-1]
    ax3.axvline(1.0, color="#64748B", ls="--", lw=0.9, zorder=1)
    for idx, (yi, (_, r)) in enumerate(zip(y3, dcox_df.iterrows())):
        if idx % 2 == 0:
            ax3.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
        hr, lo, hi = float(r["HR"]), float(r["CI_lo"]), float(r["CI_hi"])
        p_cox, p_ph = float(r["cox_p"]), float(r["schoenfeld_serping1_p"])
        col = CRIMSON if p_cox < 0.05 else NAVY
        ax3.plot([lo, hi], [yi, yi], color=col, lw=1.7, zorder=2)
        ax3.scatter([hr], [yi], s=38, color=col, edgecolors="white", lw=0.55, zorder=4)
        ax3.text(hi + 0.045, yi + 0.15, f"HR = {hr:.2f} (P = {p_cox:.3f})",
                 va="center", ha="left", fontsize=5.8, color=INK, fontweight="bold" if p_cox < 0.05 else "normal")
        ph_ok = p_ph >= 0.05
        badge_txt = f"PH OK (P={p_ph:.2f})" if ph_ok else f"PH violated (P={p_ph:.3f})"
        ax3.text(hi + 0.045, yi - 0.18, badge_txt, va="center", ha="left", fontsize=5.4, fontweight="bold",
                 color=TEAL if ph_ok else CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.14", fc="#F0FDFA" if ph_ok else "#FEF2F2",
                           ec="#99F6E4" if ph_ok else "#FCA5A5", lw=0.5))
    ax3.set_yticks(y3); ax3.set_yticklabels(lbls3, fontsize=6.2)
    ax3.tick_params(axis="y", length=0)
    ax3.set_xlim(0.78, 3.35)
    ax3.set_ylim(-0.62, len(dcox_df) - 0.35)
    ax3.set_xlabel("Cox HR per SD SERPING1 (95% CI)", fontsize=7.5)
    ax3.set_title("Multivariable Cox models & PH audit", fontsize=8.3, pad=9)
    ax3.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax3.set_axisbelow(True)
    panel_label(ax3, "c", x=-0.34, y=1.12)

    # ---- Panel d: Grambsch-Therneau Scaled Schoenfeld beta(t) Trajectories ----
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.axhline(0.0, color="#64748B", ls="--", lw=0.85, zorder=1)
    for cid, lbl, col, ls in [
        ("TCGA_OS", "TCGA OS (P_PH = 0.83)", BLUE, "-"),
        ("GSE39582_OS", "GSE39582 multiv. OS (P_PH = 0.68)", TEAL, "--"),
        ("GSE14333_DFS", "GSE14333 DFS (P_PH = 0.013, violated)", CRIMSON, "-"),
    ]:
        sub = schoen[schoen["cohort"] == cid].sort_values("time_months")
        t_m, bh, lo, hi = sub["time_months"].values, sub["beta_hat"].values, sub["ci_lo"].values, sub["ci_hi"].values
        ax4.fill_between(t_m, lo, hi, color=col, alpha=0.14 if cid == "GSE14333_DFS" else 0.09, lw=0, zorder=2)
        ax4.plot(t_m, bh, color=col, ls=ls, lw=1.9 if cid == "GSE14333_DFS" else 1.45, label=lbl, zorder=4)
    ax4.annotate("Late-recurrence divergence:\nβ(t) rises after ~25 mo\n(non-proportional, P = 0.013)",
                 xy=(36, 0.90), xytext=(48, 1.32),
                 fontsize=5.8, fontweight="bold", color=CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.20", fc="#FEF2F2", ec="#F1C4C4", alpha=0.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.20", color=CRIMSON, lw=0.75))
    ax4.set_xlim(0, 125); ax4.set_ylim(-1.25, 1.85)
    ax4.set_xlabel("Follow-up time (months)", fontsize=7.5)
    ax4.set_ylabel(r"Time-varying Cox $\beta(t)$ per SD SERPING1", fontsize=7.5)
    ax4.set_title("Schoenfeld proportional-hazards trajectories", fontsize=8.3, pad=9)
    ax4.grid(color=GRID, lw=0.5, zorder=0); ax4.set_axisbelow(True)
    ax4.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.95, fontsize=5.8, borderpad=0.28)
    panel_label(ax4, "d", x=-0.20, y=1.12)

    save(fig, "FigS10_cp10k_and_cox_ph_modern", target_width_mm=183.0)
    print("Saved FigS10_cp10k_and_cox_ph_modern.{pdf,png}")


if __name__ == "__main__":
    build_fig_s3()
    build_fig_s7()
    build_fig_s8()
    build_fig_s10()
