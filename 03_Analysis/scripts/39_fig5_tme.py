#!/usr/bin/env python3
"""Fig5 两面板肿瘤微环境：(a) SERPING1-high 免疫抑制微环境 (b) 单细胞定位。合并原 Fig5(microenv)+Fig6(celltype)。
美化：类别配色+数值标签+显著性星号+谱系分组高亮(基质/髓系/上皮)。"""
import sys, os, csv, gzip
import numpy as np
from collections import defaultdict
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

INK = C["ink"]
GRID = "#ECECEC"
DATA = "03_Analysis/data/"
GEO = "02_Data/GEO/"

# ---- (a) 免疫抑制微环境 -------------------------------------------------
CAT = {
    "补体": ("Complement", "#D73027"),
    "免疫检查点": ("Immune checkpoint", "#4575B4"),
    "巨噬细胞": ("Macrophage", "#E08214"),
    "T细胞": ("T cell", "#8073AC"),
}
genes, cats, lfc, p = [], [], [], []
for r in csv.DictReader(open(DATA + "serping1_high_low_panel_regenerated.tsv"), delimiter="\t"):
    genes.append(r["gene"]); cats.append(r["category"])
    lfc.append(float(r["log2FC"])); p.append(float(r["p"]))
order = np.argsort(lfc)[::-1]
genes = [genes[i] for i in order]; cats = [cats[i] for i in order]
lfc = [lfc[i] for i in order]; p = [p[i] for i in order]

# ---- (b) 单细胞定位 -----------------------------------------------------
celltype = {}
with gzip.open(GEO + "GSE178341_cluster.csv.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
    icell = hdr.index("sampleID"); ityp = hdr.index("clMidwayPr")
    for line in fh:
        pp = line.rstrip("\n").split(",")
        if len(pp) > ityp:
            celltype[pp[icell]] = pp[ityp]
expr = {}
for line in open(DATA + "gse178341_serping1_cells.tsv"):
    c, v = line.rstrip("\n").split("\t")
    if c != "cellID":
        expr[c] = float(v)
total = defaultdict(float); count = defaultdict(int)
for cid, ct in celltype.items():
    count[ct] += 1; total[ct] += expr.get(cid, 0.0)
means = {ct: total[ct] / count[ct] for ct in count}
order_b = sorted(means, key=means.get, reverse=True)[:10]

CELL = {
    "Fibro": ("Fibroblast", "Stromal"),
    "Peri": ("Pericyte", "Stromal"),
    "SmoothMuscle": ("Smooth muscle", "Stromal"),
    "Endo": ("Endothelial", "Stromal"),
    "Schwann": ("Schwann", "Stromal"),
    "Macro": ("Macrophage", "Myeloid"),
    "Mono": ("Monocyte", "Myeloid"),
    "DC": ("Dendritic", "Myeloid"),
    "Granulo": ("Granulocyte", "Myeloid"),
    "Epi": ("Epithelial", "Epithelial"),
}
COMP_COLOR = {"Stromal": "#E08214", "Myeloid": "#4575B4", "Epithelial": "#9E9E9E"}

fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.6), gridspec_kw={"width_ratios": [1.25, 1.0]})

# ---- (a) ----
ax = axes[0]
y = np.arange(len(genes))[::-1]
for i, (g_, c, l, pv) in enumerate(zip(genes, cats, lfc, p)):
    col = CAT[c][1]
    alpha = 0.9 if pv < 0.05 else 0.45
    ax.barh(y[i], l, height=0.62, color=col, alpha=alpha, zorder=2, edgecolor="none")
    # 数值标签
    lab = f"{l:+.2f}"
    ax.text(l + (0.05 if l >= 0 else -0.05), y[i], lab, va="center",
            ha="left" if l >= 0 else "right", fontsize=6, color=INK,
            fontweight="bold" if pv < 0.05 else "normal")
    if pv < 0.05:
        s = "***" if pv < 1e-3 else "**" if pv < 0.01 else "*"
        ax.text(l + (0.55 if l >= 0 else -0.55), y[i], s, va="center",
                ha="left" if l >= 0 else "right", fontsize=7, color=INK)
ax.axvline(0, color=INK, lw=0.8)
ax.set_yticks(y); ax.set_yticklabels(genes, fontsize=6.5)
ax.set_xlabel("log2 fold-change (SERPING1-high vs low)")
ax.set_title("Immune-infiltrated, checkpoint-rich TME", fontsize=8.5)
ax.set_xlim(-0.8, 3.2)
ax.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
handles = [mpatches.Patch(color=CAT[c][1], label=CAT[c][0]) for c in CAT]
ax.legend(handles=handles, frameon=False, loc="lower right", fontsize=6.5, handlelength=1.0)
panel_label(ax, "a")

# ---- (b) ----
ax = axes[1]
names = [CELL[c][0] for c in order_b]
comps = [CELL[c][1] for c in order_b]
vals = [means[c] for c in order_b]
cols = [COMP_COLOR[comp] for comp in comps]
x = np.arange(len(order_b))
ax.bar(x, vals, color=cols, alpha=0.9, width=0.62, edgecolor="none", zorder=2)
for i, v in enumerate(vals):
    ax.text(i, v + max(vals) * 0.03, f"{v:.2f}", ha="center", fontsize=6.5, color=INK)
ax.set_xticks(x); ax.set_xticklabels(names, rotation=45, ha="right", fontsize=6.5)
ax.set_ylabel("Mean SERPING1 (UMI)")
ax.set_title("Single-cell localization (GSE178341)", fontsize=8.5)
ax.set_ylim(0, max(vals) * 1.18)
ax.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
handles = [mpatches.Patch(color=COMP_COLOR[k], label=k) for k in ("Stromal", "Myeloid", "Epithelial")]
ax.legend(handles=handles, frameon=False, loc="upper right", fontsize=6.5, handlelength=1.0)
panel_label(ax, "b")

fig.suptitle("SERPING1 in the tumour microenvironment", fontsize=10, y=1.02)
plt.subplots_adjust(wspace=0.22, top=0.86, bottom=0.13, left=0.07, right=0.97)
save(fig, "Fig5_SERPING1_tme")
print("Fig5 两面板 TME 图已出（免疫抑制微环境 + 单细胞定位）")
