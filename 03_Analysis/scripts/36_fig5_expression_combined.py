#!/usr/bin/env python3
"""Fig5 三面板 SERPING1 表达：(a) tumor/normal (TCGA, FPKM) + (b) TCGA MSI + (c) GSE39582 MMR。
合并原 Fig5(tumor_normal) 与 Fig6(MSI_enrichment)，统一 box+jitter 风格 + 面板标签 + P 值标注。
"""
import sys, os, csv
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

DATA = "03_Analysis/data/"


def jitter(arr, seed, scale=0.06):
    return np.random.default_rng(seed).normal(0, scale, len(arr))


def boxpanel(ax, groups, labels, ylabel, title, stats_note, panel, colors, log_scale=False):
    """groups: list of arrays (left→right). colors: list matching groups."""
    bp = ax.boxplot(groups, positions=np.arange(len(groups)), widths=0.5,
                    patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", lw=1.2),
                    boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
    for patch, col in zip(bp["boxes"], colors):
        patch.set_facecolor(col); patch.set_alpha(0.9); patch.set_edgecolor(C["ink"])
    for i, arr in enumerate(groups):
        ax.scatter(i + jitter(arr, seed=100 + i), arr, s=9, color=C["ink"],
                   alpha=0.35, edgecolors="none", zorder=3, linewidths=0)
    ax.set_xticks(np.arange(len(groups)))
    ax.set_xticklabels(labels)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=8.5)
    if log_scale:
        ax.set_yscale("log")
    ax.grid(axis="y", color=C["grid"], lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.text(0.5, 0.97, stats_note, transform=ax.transAxes, ha="center", va="top",
            fontsize=7.5, color=C["ink"])
    panel_label(ax, panel)


# ---- (a) tumor vs normal -----------------------------------------------------
g, v = [], []
with open(DATA + "serping1_tumor_normal.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        g.append(r["group"]); v.append(float(r["SERPING1_FPKM"]))
g = np.array(g); v = np.array(v)
tumor = v[g == "Tumor"]; normal = v[g == "Normal"]
lfc = np.log2(np.median(tumor) / np.median(normal))
_, p_tn = stats.mannwhitneyu(tumor, normal, alternative="two-sided")

# ---- (b) TCGA MSI ------------------------------------------------------------
z, msi = [], []
with open(DATA + "serping1_subtypes.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["msi"] == "":
            continue
        z.append(float(r["SERPING1_z"])); msi.append(float(r["msi"]))
z = np.array(z); msi = np.array(msi)
mh = z[msi >= 0.4]; ms = z[msi < 0.4]
_, p_tcga = stats.mannwhitneyu(mh, ms, alternative="two-sided")

# ---- (c) GSE39582 MMR --------------------------------------------------------
gv, gm = [], []
with open(DATA + "gse39582_serping1.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["mmr"] in ("dMMR", "pMMR"):
            gv.append(float(r["SERPING1"])); gm.append(r["mmr"])
gv = np.array(gv); gm = np.array(gm)
dmmr = gv[gm == "dMMR"]; pmmr = gv[gm == "pMMR"]
_, p_gse = stats.mannwhitneyu(dmmr, pmmr, alternative="two-sided")

fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.3))

boxpanel(axes[0], [tumor, normal],
         [f"Tumor\n(n = {len(tumor)})", f"Normal\n(n = {len(normal)})"],
         "SERPING1 (FPKM, log)", "TCGA tumor vs normal",
         f"log2FC = {lfc:.2f}\nP = {p_tn:.1e}", "a",
         [C["risk"], C["protect"]], log_scale=True)

boxpanel(axes[1], [ms, mh],
         [f"MSS\n(n = {len(ms)})", f"MSI-H\n(n = {len(mh)})"],
         "SERPING1 (z-score)", "TCGA MSI status",
         f"MSI-H {np.median(mh):.2f} vs MSS {np.median(ms):.2f}\nP = {p_tcga:.1e}", "b",
         [C["protect"], C["risk"]])

boxpanel(axes[2], [pmmr, dmmr],
         [f"pMMR\n(n = {len(pmmr)})", f"dMMR\n(n = {len(dmmr)})"],
         "SERPING1 (expression)", "GSE39582 MMR status",
         f"dMMR {np.median(dmmr):.2f} vs pMMR {np.median(pmmr):.2f}\nP = {p_gse:.1e}", "c",
         [C["protect"], C["risk"]])

fig.suptitle("SERPING1 expression in colorectal cancer", fontsize=10, y=1.02)
plt.subplots_adjust(wspace=0.35, top=0.84, bottom=0.16, left=0.08, right=0.98)
save(fig, "Fig5_SERPING1_expression")
print("Fig5 三面板合并图已出（tumor/normal + TCGA MSI + GSE39582 MMR）")
