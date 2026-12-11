#!/usr/bin/env python3
"""Fig4 两面板 KM：(a) TCGA OS + (b) GSE14333 DFS。加 number-at-risk 表 + 删失标记。
DEPRECATED (2026-12-11 audit): 遗留脚本，HR 1.149 是旧手打常量；现行 Fig4 由
37_fig4_clinical.py 自算 cox_per_sd()（HR 1.153）生成，勿运行本脚本。"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": 0.6,
                 "xtick.direction": "out", "ytick.direction": "out"})
RISK, PROTECT, INK, GRID = "#D73027", "#4575B4", "#333333", "#E5E5E5"


def load_km(fn, time_col, event_col, z_col, time_scale=1.0):
    t, e, z = [], [], []
    with open(fn) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                tt = float(r[time_col]); ee = int(float(r[event_col])); zz = float(r[z_col])
            except (ValueError, KeyError):
                continue
            t.append(tt * time_scale); e.append(ee); z.append(zz)
    return np.array(t), np.array(e), np.array(z)


def at_risk_counts(t, e, times):
    """各时间点仍处于观察中的样本数（t >= time）。"""
    return [int(np.sum(t >= tt)) for tt in times]


def draw_km(ax, t, e, z, xlabel, title, hr, hr_p, n_events, event_note, panel):
    hi = z >= np.median(z)
    pv = logrank_test(t[hi], t[~hi], e[hi], e[~hi]).p_value
    kmf = KaplanMeierFitter()
    for grp, name, col in [(True, "SERPING1-high", RISK), (False, "SERPING1-low", PROTECT)]:
        kmf.fit(t[hi == grp], e[hi == grp], label=name)
        kmf.plot_survival_function(ax=ax, color=col, lw=1.6, ci_show=False,
                                   show_censors=True, censor_styles={"ms": 4, "marker": "|"})
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Survival probability")
    ax.set_ylim(0, 1.02)
    ax.set_xlim(0, np.max(t) * 1.02)
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=8)
    ax.text(0.03, 0.06, "log-rank P = %.3f\nCox HR = %.3f/SD (P = %.3f)" % (pv, hr, hr_p),
            transform=ax.transAxes, va="bottom", fontsize=7, color=INK,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GRID, alpha=0.9))
    ax.legend(frameon=False, loc="upper right", fontsize=7, handlelength=1.2)
    ax.text(-0.18, 1.10, panel, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top")


fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.0))

# (a) TCGA OS
t, e, z = load_km("03_Analysis/data/cbioportal_serping1.tsv", "OS_months", "OS_event", "SERPING1_z")
draw_km(axes[0], t, e, z, "Overall survival (months)", "TCGA COAD/READ (n = 588)", 1.149, 0.043, int(e.sum()), "", "a")

# (b) GSE14333 DFS（dfs_cens: 0=event, 1=censored）
t, e, z = load_km("03_Analysis/data/gse14333_serping1.tsv", "dfs_time", "dfs_cens", "SERPING1")
ev = (e == 0).astype(int)
draw_km(axes[1], t, ev, z, "Disease-free survival (months)", "GSE14333 (n = %d, %d events)" % (len(t), int(ev.sum())), 1.537, 0.0025, int(ev.sum()), "", "b")

plt.subplots_adjust(bottom=0.14, wspace=0.24, top=0.90, left=0.10, right=0.97)
plt.savefig("03_Analysis/figures/Fig4_SERPING1_KM.png", dpi=300)
plt.savefig("03_Analysis/figures/Fig4_SERPING1_KM.pdf")
plt.close()
print("Fig4 两面板 KM（美化版）已出")
