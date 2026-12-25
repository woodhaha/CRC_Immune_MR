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

fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.7), gridspec_kw={"width_ratios": [1.22, 1.0]})

# ---- (a) ----
ax = axes[0]
y = np.arange(len(genes))[::-1]
for i, (g_, c, l, pv) in enumerate(zip(genes, cats, lfc, p)):
    if i % 2 == 0:
        ax.axhspan(y[i] - 0.45, y[i] + 0.45, color="#F7F8FA", lw=0, zorder=0)
    col = CAT[c][1]
    alpha = 0.90 if pv < 0.05 else 0.45
    ax.barh(y[i], l, height=0.62, color=col, alpha=alpha, zorder=2, edgecolor="white", linewidth=0.35)
    # 合并数值与星号，紧凑贴柱尖
    s = "***" if pv < 1e-3 else "**" if pv < 1e-2 else "*" if pv < 0.05 else ""
    lab = f"{l:+.2f}{s}"
    ax.text(l + (0.045 if l >= 0 else -0.045), y[i], lab, va="center",
            ha="left" if l >= 0 else "right", fontsize=6.6, color=INK,
            fontweight="bold" if pv < 0.05 else "normal")
ax.axvline(0, color=INK, lw=0.8, zorder=3)
ax.set_yticks(y); ax.set_yticklabels(genes, fontsize=7.0)
ax.tick_params(axis="y", length=0)
ax.set_xlabel(r"$\log_2$ fold-change (SERPING1-high vs low)", fontsize=8.2)
ax.set_title("Immune-infiltrated, checkpoint-rich TME", fontsize=8.6, pad=9)
ax.set_xlim(-0.78, 2.75)
ax.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
handles = [mpatches.Patch(color=CAT[c][1], label=CAT[c][0]) for c in CAT]
ax.legend(handles=handles, frameon=True, facecolor="white", edgecolor="#E2E5EA",
          framealpha=0.94, loc="lower right", fontsize=6.8, handlelength=1.0)
panel_label(ax, "a", x=-0.16, y=1.10)

# ---- (b) ----
ax = axes[1]
names = [CELL[c][0] for c in order_b]
comps = [CELL[c][1] for c in order_b]
vals = [means[c] for c in order_b]
cols = [COMP_COLOR[comp] for comp in comps]
x = np.arange(len(order_b))
ax.bar(x, vals, color=cols, alpha=0.92, width=0.64, edgecolor="white", linewidth=0.4, zorder=2)
for i, v in enumerate(vals):
    ax.text(i, v + max(vals) * 0.025, f"{v:.2f}", ha="center", va="bottom", fontsize=6.6, color=INK)
ax.set_xticks(x); ax.set_xticklabels(names, rotation=40, ha="right", fontsize=7.0)
ax.set_ylabel("Mean SERPING1 (UMI)", fontsize=8.2)
ax.set_title("Single-cell localization (GSE178341)", fontsize=8.6, pad=9)
ax.set_ylim(0, max(vals) * 1.18)
ax.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
handles = [mpatches.Patch(color=COMP_COLOR[k], label=k) for k in ("Stromal", "Myeloid", "Epithelial")]
ax.legend(handles=handles, frameon=True, facecolor="white", edgecolor="#E2E5EA",
          framealpha=0.94, loc="upper right", fontsize=7.0, handlelength=1.0)
panel_label(ax, "b", x=-0.18, y=1.10)

fig.suptitle("SERPING1 in the tumour microenvironment", fontsize=10.0, fontweight="bold", y=0.985)
plt.subplots_adjust(wspace=0.28, top=0.84, bottom=0.19, left=0.09, right=0.98)
save(fig, "Fig5_SERPING1_tme", target_width_mm=180.0)
print("Fig5 两面板 TME 图已出（免疫抑制微环境 + 单细胞定位）")
