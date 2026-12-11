#!/usr/bin/env python3
"""Fig 3 = 两面板共定位图（(a) 区域关联 twin-axis + (b) 配对散点）。

为什么存在：11-16 的决定是把「原 Fig3 散点」和「原 FigS1 locuszoom（twin 轴区域关联）」合并成
两面板 Fig 3；但两个旧脚本各自只画其中一半——`34_fig3_coloc_scatter_legacy.py`（已废弃）只画散点、
`figs_supplementary.py:fig_s1_locuszoom()` 只画区域关联。重跑单面板脚本会把已合并的图
**降级成单面板**（本轮就踩过：caption 被改成单面板去迁就退化的图，方向反了）。
本脚本把两半合成一张图，输出稿件用的 Fig3_SERPING1_coloc.{pdf,png}。
用法：python 51_fig3_coloc_merged.py     （从项目根目录跑）
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from matplotlib.colors import Normalize
from matplotlib.cm import viridis, ScalarMappable
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style import C, panel_label, save

rcParams["pdf.fonttype"] = 42
DATA = "03_Analysis/data/"

pos, pp, pc = [], [], []
with open(DATA + "coloc_serping1.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        pos.append(int(float(r["POS"])) / 1e6)
        pp.append(float(r["p_pqtl"]))
        pc.append(float(r["p_crc"]))
pos, pp, pc = np.array(pos), np.array(pp), np.array(pc)
lp, lc = -np.log10(pp), -np.log10(pc)
lead = int(np.argmin(pp))
LP_CAP, LC_CAP = 30.0, 8.0
lp_c, lc_c = np.minimum(lp, LP_CAP), np.minimum(lc, LC_CAP)
print(f"变异数 n = {len(pos)}，lead chr11:{pos[lead] * 1e6:,.0f} Mb, pQTL P = {pp[lead]:.2e}")

# PP.H4 从落盘 coloc 汇总读（数据源 06_coloc.R 的 coloc.abf 输出），不手打；
# assert 对稿值 86.4%，源数据若变会直接报错而非静默漂移。
_coloc = {}
for r in csv.DictReader(open(DATA + "coloc_summary.tsv"), delimiter="\t"):
    _coloc[r["field"]] = float(r["value"])
PP_H4 = _coloc["PP.H4.abf"]
assert abs(PP_H4 - 0.864) < 0.01, f"PP.H4={PP_H4:.4f} 偏离稿件 86.4%（检查 06_coloc.R）"
print(f"PP.H4 = {PP_H4:.4f}（assert 通过，≈86.4%）")

fig, (ax1, ax3) = plt.subplots(1, 2, figsize=(8.4, 3.5))

# ---- (a) 区域关联：左轴 pQTL(红) / 右轴 CRC GWAS(蓝) ----
ax1.scatter(pos, lp_c, s=16, c=C["risk"], alpha=0.55, edgecolors="none", zorder=2)
ax1.scatter([pos[lead]], [lp_c[lead]], s=80, c=C["risk"], edgecolors=C["ink"], linewidths=0.8, zorder=4)
ax1.set_xlabel("Chromosome 11 position (Mb, hg19)")
ax1.set_ylabel(r"$-\log_{10}(P)$  pQTL (CKB)", color=C["risk"])
ax1.tick_params(axis="y", labelcolor=C["risk"])
ax1.grid(axis="y", color=C["grid"], lw=0.5, alpha=0.5, zorder=0)
ax1.set_ylim(0, LP_CAP * 1.06)   # lead pQTL (-log10P ≈ 283) 截断到 30，避免单点压扁区域信号
ax2 = ax1.twinx()
ax2.scatter(pos, lc_c, s=16, c=C["protect"], alpha=0.55, edgecolors="none", zorder=2)
ax2.scatter([pos[lead]], [lc_c[lead]], s=80, c=C["protect"], edgecolors=C["ink"], linewidths=0.8, zorder=4)
ax2.set_ylabel(r"$-\log_{10}(P)$  CRC GWAS (BBJ)", color=C["protect"])
ax2.tick_params(axis="y", labelcolor=C["protect"])
ax2.set_ylim(0, LC_CAP * 1.06)
ax2.spines["right"].set_visible(True)   # plot_style 全局关掉了右框线，twinx 轴必须显式打开
ax1.set_title("Regional association, chr11 cis region", fontsize=8.5)
ax1.legend(handles=[Line2D([0], [0], marker="o", linestyle="none", color=C["risk"], label="pQTL (CKB)"),
                    Line2D([0], [0], marker="o", linestyle="none", color=C["protect"], label="CRC GWAS (BBJ)")],
           frameon=False, fontsize=7, loc="upper left")
panel_label(ax1, "a")

# ---- (b) 配对散点（按 CRC 显著性 viridis 渐变）----
norm_b = Normalize(vmin=0, vmax=LC_CAP)
sc = ax3.scatter(lp_c, lc_c, s=12, c=viridis(norm_b(lc_c)), alpha=0.75,
                 edgecolors="none", zorder=2, rasterized=True)
cbar = fig.colorbar(ScalarMappable(norm=norm_b, cmap=viridis), ax=ax3,
                    shrink=0.85, pad=0.02)
cbar.set_label(r"$-\log_{10}(P)$ CRC", fontsize=7)
cbar.ax.tick_params(labelsize=6)
ax3.scatter([lp_c[lead]], [lc_c[lead]], s=70, c=C["risk"], edgecolors=C["ink"],
            linewidths=0.8, zorder=4)
ax3.annotate("Lead pQTL\n(rs34052104)", (lp_c[lead], lc_c[lead]), textcoords="offset points",
             xytext=(-8, -18), fontsize=7, fontweight="bold", color=C["risk"], ha="right")
ax3.set_xlabel(r"$-\log_{10}(P)$  pQTL (SERPING1)")
ax3.set_ylabel(r"$-\log_{10}(P)$  CRC GWAS")
ax3.set_xlim(0, LP_CAP * 1.04)
ax3.set_ylim(0, LC_CAP * 1.04)
ax3.set_title("Colocalization, chr11 cis region (n = %d)" % len(pos), fontsize=8.5)
ax3.text(0.03, 0.95, "PP.H4 = %.1f%%" % (PP_H4 * 100), transform=ax3.transAxes, va="top",
         fontsize=8, fontweight="bold", color=C["ink"])
panel_label(ax3, "b")

fig.tight_layout()
save(fig, "Fig3_SERPING1_coloc")
print("Fig3 两面板（a 区域关联 + b 共定位散点）已出")
