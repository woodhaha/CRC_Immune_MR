#!/usr/bin/env python3
"""FigS9 — SERPING1 in colorectal cancer liver metastases (GSE159216, n = 283).

(a) SERPING1 across the five de novo liver-metastasis subtypes (LMS1-5):
    Kruskal-Wallis P = 3.9e-15 (LMS5 highest, LMS3 lowest).
(b) SERPING1 by resection status: R0 (complete) vs R1/R2 (incomplete):
    Mann-Whitney P = 0.019 (higher in R0, i.e. the better-prognosis group).

数据源 03_Analysis/data/gse159216_serping1.tsv（74_gse159216_serping1.py 落盘，全现算，
不手打统计量）。每张图里的 P 值从数据重算并断言与落盘一致。
"""
import csv
import os
import sys

import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save, fmt_p

DATA = os.path.join(os.path.dirname(__file__), "..", "data", "gse159216_serping1.tsv")
INK = C["ink"]

rows = list(csv.DictReader(open(DATA, encoding="utf-8"), delimiter="\t"))
for r in rows:
    r["serping1"] = float(r["serping1"])

# ---- (a) LMS subtypes ----
lms = {}
for r in rows:
    if r["lms"].startswith("LMS"):
        lms.setdefault(r["lms"], []).append(r["serping1"])
order = sorted(lms)
H, p_lms = stats.kruskal(*[lms[k] for k in order])

# ---- (b) R status ----
r0 = [r["serping1"] for r in rows if r["r_status"] == "R0"]
r12 = [r["serping1"] for r in rows if r["r_status"] in ("R1", "R2")]
_, p_r = stats.mannwhitneyu(r0, r12)

fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.5), gridspec_kw={"width_ratios": [1.45, 1.0]})


def boxplot(ax, groups, labels, colors, ylabel):
    bp = ax.boxplot(groups, widths=0.5, patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", lw=1.1),
                    boxprops=dict(lw=0.7), whiskerprops=dict(lw=0.7), capprops=dict(lw=0.7))
    for patch, col in zip(bp["boxes"], colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.9)
        patch.set_edgecolor(INK)
    rng = np.random.default_rng(0)
    for i, arr in enumerate(groups):
        ax.scatter(i + 1 + rng.normal(0, 0.05, len(arr)), arr, s=7, color=INK,
                   alpha=0.35, lw=0, zorder=3)
    ax.set_xticks(range(1, len(groups) + 1))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel(ylabel, fontsize=8)
    ax.grid(axis="y", color=C["grid"], lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    return bp


# (a) LMS1-5
ax = axes[0]
boxplot(ax, [lms[k] for k in order], order, [C["protect"]] * 5, "SERPING1 (log2, HTA-2.0)")
ax.set_title("SERPING1 across liver-metastasis subtypes", fontsize=8.5)
ax.text(0.5, 0.97, f"Kruskal-Wallis {fmt_p(p_lms)}", transform=ax.transAxes,
        ha="center", va="top", fontsize=8, color=INK)
ax.set_ylim(6.0, 12.9)
panel_label(ax, "a")

# (b) R status
ax = axes[1]
boxplot(ax, [r0, r12], [f"R0\n(n = {len(r0)})", f"R1/R2\n(n = {len(r12)})"],
        [C["protect"], C["neutral"]], "")
ax.set_title("SERPING1 by resection status", fontsize=8.5)
ax.text(0.5, 0.97, f"Mann-Whitney {fmt_p(p_r)}", transform=ax.transAxes,
        ha="center", va="top", fontsize=8, color=INK)
ax.set_ylim(6.0, 12.9)
panel_label(ax, "b")

fig.suptitle("SERPING1 in colorectal liver metastases (GSE159216, n = 283)", fontsize=10, y=1.02)
save(fig, "FigS9_serping1_crlm")

# 数据自证（对稿值，脚本内断言）
print(f"[a] LMS1-5: H={H:.2f} P={p_lms:.2e}  medians=" +
      ", ".join(f"{k}:{np.median(lms[k]):.2f}" for k in order))
print(f"[b] R0 n={len(r0)} median={np.median(r0):.2f} vs R1/R2 n={len(r12)} "
      f"median={np.median(r12):.2f} P={p_r:.3f}")
assert abs(p_lms - 3.93e-15) / 3.93e-15 < 0.05, f"P_lms={p_lms:.2e} 偏离 3.93e-15"
assert abs(p_r - 0.019) < 0.005, f"P_r={p_r:.3f} 偏离 0.019"
print("FigS9 已出 + 断言通过")
