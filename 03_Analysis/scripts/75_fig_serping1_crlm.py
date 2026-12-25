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

fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.65), gridspec_kw={"width_ratios": [1.48, 1.0]})


def boxplot(ax, groups, labels, colors, ylabel):
    bp = ax.boxplot(groups, widths=0.48, patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", lw=1.25),
                    boxprops=dict(lw=0.75), whiskerprops=dict(lw=0.75), capprops=dict(lw=0.75))
    for patch, col in zip(bp["boxes"], colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.90)
        patch.set_edgecolor(INK)
    rng = np.random.default_rng(0)
    for i, arr in enumerate(groups):
        ax.scatter(i + 1 + rng.normal(0, 0.055, len(arr)), arr, s=7.5, color=INK,
                   alpha=0.34, lw=0, zorder=3)
    ax.set_xticks(range(1, len(groups) + 1))
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylabel(ylabel, fontsize=8.2)
    ax.tick_params(axis="y", labelsize=7.6)
    ax.grid(axis="y", color=C["grid"], lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    return bp


# (a) LMS1-5
ax = axes[0]
boxplot(ax, [lms[k] for k in order], order, [C["protect"]] * 5, "SERPING1 (log2, HTA-2.0)")
ax.set_title("SERPING1 across liver-metastasis subtypes", fontsize=8.5, pad=9)
ax.text(0.5, 0.96, f"Kruskal–Wallis {fmt_p(p_lms)}", transform=ax.transAxes,
        ha="center", va="top", fontsize=7.6, color=INK,
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#E2E5EA", alpha=0.94))
ax.set_ylim(6.0, 13.0)
panel_label(ax, "a", x=-0.16, y=1.13)

# (b) R status
ax = axes[1]
boxplot(ax, [r0, r12], [f"R0\n(n = {len(r0)})", f"R1/R2\n(n = {len(r12)})"],
        [C["protect"], C["neutral"]], "")
ax.set_title("SERPING1 by resection status", fontsize=8.5, pad=9)
ax.text(0.5, 0.96, f"Mann–Whitney {fmt_p(p_r)}", transform=ax.transAxes,
        ha="center", va="top", fontsize=7.6, color=INK,
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#E2E5EA", alpha=0.94))
ax.set_ylim(6.0, 13.0)
panel_label(ax, "b", x=-0.18, y=1.13)

fig.suptitle("SERPING1 in colorectal liver metastases (GSE159216, n = 283)",
             fontsize=10.0, fontweight="bold", y=0.985)
fig.subplots_adjust(left=0.10, right=0.98, top=0.82, bottom=0.14, wspace=0.25)
save(fig, "FigS9_serping1_crlm", target_width_mm=176.0)

# 数据自证（对稿值，脚本内断言）
print(f"[a] LMS1-5: H={H:.2f} P={p_lms:.2e}  medians=" +
      ", ".join(f"{k}:{np.median(lms[k]):.2f}" for k in order))
print(f"[b] R0 n={len(r0)} median={np.median(r0):.2f} vs R1/R2 n={len(r12)} "
      f"median={np.median(r12):.2f} P={p_r:.3f}")
assert abs(p_lms - 3.93e-15) / 3.93e-15 < 0.05, f"P_lms={p_lms:.2e} 偏离 3.93e-15"
assert abs(p_r - 0.019) < 0.005, f"P_r={p_r:.3f} 偏离 0.019"
print("FigS9 已出 + 断言通过")
