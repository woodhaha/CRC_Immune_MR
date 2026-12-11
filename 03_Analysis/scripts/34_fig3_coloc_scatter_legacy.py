#!/usr/bin/env python3
"""DEPRECATED — Fig3 共定位散点（单面板，viridis + lead 高亮 + PP.H4 框）。

已被 51_fig3_coloc_merged.py 取代（两面板：区域关联 + 共定位散点）。
本脚本与合并版写同一输出名 Fig3_SERPING1_coloc.pdf，重跑会覆盖合并版、吃掉 (a) 面板
=> 加硬闸门禁止运行；单面板实现仅作历史参考保留在下方。
"""
raise SystemExit(
    "DEPRECATED: 34 是单面板脚本，会覆盖 Fig3 合并版（吃掉 (a) 区域关联面板）。\n"
    "请改跑 51_fig3_coloc_merged.py（两面板）。"
)
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams["pdf.fonttype"] = 42  # 避免 Type3 字体（出版方要求可编辑文本）
from matplotlib.colors import Normalize
from matplotlib.cm import viridis, ScalarMappable

rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": 0.6,
                 "xtick.direction": "out", "ytick.direction": "out"})
INK, RISK, GRID = "#333333", "#D73027", "#E5E5E5"

pos, pp, pc = [], [], []
with open("03_Analysis/data/coloc_serping1.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        pos.append(int(float(r["POS"]))); pp.append(float(r["p_pqtl"])); pc.append(float(r["p_crc"]))
pp, pc = np.array(pp), np.array(pc)
lp = -np.log10(pp)
lc = -np.log10(pc)
lead = int(np.argmin(pp))

# cap −log10 防 lead (283) 压爆轴
LP_CAP, LC_CAP = 30.0, 8.0
lp_c = np.minimum(lp, LP_CAP)
lc_c = np.minimum(lc, LC_CAP)

fig, ax = plt.subplots(figsize=(3.8, 3.4))
# 背景点按 −log10(p_crc) viridis 渐变
norm = Normalize(vmin=0, vmax=LC_CAP)
cols = viridis(norm(lc_c))
ax.scatter(lp_c, lc_c, s=12, c=cols, alpha=0.7, edgecolors="none", zorder=2, rasterized=True)
# lead pQTL 高亮
ax.scatter([lp_c[lead]], [lc_c[lead]], s=70, c=RISK, edgecolors=INK,
           linewidths=0.8, zorder=4, label="Lead pQTL\n(rs34052104)")
ax.annotate("Lead pQTL", (lp_c[lead], lc_c[lead]), textcoords="offset points",
            xytext=(-6, 10), fontsize=7, fontweight="bold", color=RISK, ha="right")
ax.set_xlabel("$-\log_{10}(P)$  pQTL (SERPING1)")
ax.set_ylabel("$-\log_{10}(P)$  CRC GWAS")
ax.set_xlim(0, LP_CAP * 1.04)
ax.set_ylim(0, LC_CAP * 1.10)
ax.grid(color=GRID, lw=0.5, zorder=0)
ax.set_axisbelow(True)
ax.set_title("Colocalization, chr11 cis region (n = %d)" % len(pp), fontsize=8)
ax.text(0.03, 0.93, "PP.H4 = 86.4%", transform=ax.transAxes, va="top", fontsize=9,
        fontweight="bold", color=INK, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=GRID, alpha=0.9))
# colorbar
sm = ScalarMappable(norm=norm, cmap=viridis); sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, shrink=0.8, pad=0.03)
cbar.set_label("$-\log_{10}(P)$ CRC", fontsize=6)
cbar.ax.tick_params(labelsize=5)
plt.tight_layout()
plt.savefig("03_Analysis/figures/Fig3_SERPING1_coloc.png", dpi=300)
plt.savefig("03_Analysis/figures/Fig3_SERPING1_coloc.pdf")
plt.close()
print("Fig3 共定位散点（美化版）已出")
