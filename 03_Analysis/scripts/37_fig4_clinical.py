#!/usr/bin/env python3
"""Fig4 五面板临床相关性：(a) TCGA OS KM (b) GSE14333 DFS KM (c) tumor/normal (d) TCGA MSI (e) GSE39582 MMR。
合并原 Fig4(KM) 与 Fig5(expression)，统一风格 + a-e 面板标签。"""
import sys, os, csv
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

DATA = "03_Analysis/data/"
RISK, PROTECT = C["risk"], C["protect"]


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


def draw_km(ax, t, e, z, xlabel, title, hr, hr_p, panel):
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
    ax.grid(axis="y", color=C["grid"], lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=8.5)
    ax.text(0.03, 0.06, "log-rank P = %.3f\nCox HR = %.3f/SD (P = %.3f)" % (pv, hr, hr_p),
            transform=ax.transAxes, va="bottom", fontsize=7, color=C["ink"],
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C["grid"], alpha=0.9))
    ax.legend(frameon=False, loc="upper right", fontsize=7, handlelength=1.2)
    panel_label(ax, panel, x=-0.18)


def cox_per_sd(t, e, z):
    """Cox HR per SD of the exposure z-score (z-scored, matching manuscript)."""
    import pandas as pd
    from lifelines import CoxPHFitter
    zs = (z - z.mean()) / z.std(ddof=1)   # sample SD, matching the manuscript's per-SD estimates
    d = pd.DataFrame({"t": t, "e": e, "z": zs})
    s = CoxPHFitter().fit(d[["t", "e", "z"]], "t", "e").summary.loc["z"]
    return float(np.exp(s["coef"])), float(s["p"])


def jitter(arr, seed, scale=0.06):
    return np.random.default_rng(seed).normal(0, scale, len(arr))


def draw_box(ax, groups, labels, ylabel, title, stats_note, panel, colors, log_scale=False):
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


# ---- KM (a,b) ----------------------------------------------------------------
t1, e1, z1 = load_km(DATA + "cbioportal_serping1.tsv", "OS_months", "OS_event", "SERPING1_z")
t2, e2, z2 = load_km(DATA + "gse14333_serping1.tsv", "dfs_time", "dfs_cens", "SERPING1")
ev2 = (e2 == 0).astype(int)  # dfs_cens: 0=event, 1=censored

# ---- box (c,d,e) -------------------------------------------------------------
# Round 2 R3M3: patient-level dedup (_RepNNN aliquots of 13 patients averaged; 456 patients)
_by_pat, normal = {}, []
for r in csv.DictReader(open(DATA + "serping1_tumor_normal.tsv"), delimiter="\t"):
    if r["group"] == "Tumor":
        _by_pat.setdefault(r["sample"][:12], []).append(float(r["SERPING1_FPKM"]))
    else:
        normal.append(float(r["SERPING1_FPKM"]))
tumor = np.array([np.mean(v) for v in _by_pat.values()]); normal = np.array(normal)
lfc = np.log2(np.median(tumor) / np.median(normal))
_, p_tn = stats.mannwhitneyu(tumor, normal, alternative="two-sided")

z, msi = [], []
for r in csv.DictReader(open(DATA + "serping1_subtypes.tsv"), delimiter="\t"):
    if r["msi"] == "":
        continue
    z.append(float(r["SERPING1_z"])); msi.append(float(r["msi"]))
z = np.array(z); msi = np.array(msi)
mh = z[msi >= 0.4]; ms = z[msi < 0.4]
_, p_tcga = stats.mannwhitneyu(mh, ms, alternative="two-sided")

# 2026-12-11 R3 m6：dMMR 对比剔除非瘤黏膜（series matrix source_name）
import gzip as _gz
_src = {}
with _gz.open("02_Data/GEO/GSE39582_series_matrix.txt.gz", "rt", errors="ignore") as _f:
    _gsms = []
    for _line in _f:
        if _line.startswith("!Sample_geo_accession"):
            _gsms = [v.strip('"') for v in _line.rstrip().split("\t")[1:]]
        if _line.startswith("!Sample_source_name_ch1"):
            _src = dict(zip(_gsms, [v.strip('"') for v in _line.rstrip().split("\t")[1:]])); break
gv, gm = [], []
for r in csv.DictReader(open(DATA + "gse39582_serping1.tsv"), delimiter="\t"):
    if r["mmr"] in ("dMMR", "pMMR") and "non tumoral" not in _src.get(r.get("sample", ""), "").lower():
        gv.append(float(r["SERPING1"])); gm.append(r["mmr"])
gv = np.array(gv); gm = np.array(gm)
dmmr = gv[gm == "dMMR"]; pmmr = gv[gm == "pMMR"]
_, p_gse = stats.mannwhitneyu(dmmr, pmmr, alternative="two-sided")

# ---- layout ----------------------------------------------------------------
fig = plt.figure(figsize=(9.0, 6.4))
gs = fig.add_gridspec(2, 6, hspace=0.45, wspace=0.55)

hr1, p1 = cox_per_sd(t1, e1, z1)
hr2, p2 = cox_per_sd(t2, ev2, z2)

ax = fig.add_subplot(gs[0, 0:3])
draw_km(ax, t1, e1, z1, "Overall survival (months)", "TCGA COAD/READ (n = %d, %d events)" % (len(t1), int(e1.sum())), hr1, p1, "a")

ax = fig.add_subplot(gs[0, 3:6])
draw_km(ax, t2, ev2, z2, "Disease-free survival (months)", "GSE14333 (n = %d, %d events)" % (len(t2), int(ev2.sum())), hr2, p2, "b")

ax = fig.add_subplot(gs[1, 0:2])
draw_box(ax, [tumor, normal], [f"Tumor\n(n = {len(tumor)})", f"Normal\n(n = {len(normal)})"],
         "SERPING1 (FPKM, log)", "TCGA COAD tumour vs normal", f"log2FC = {lfc:.2f}\nP = {p_tn:.1e}",
         "c", [RISK, PROTECT], log_scale=True)

ax = fig.add_subplot(gs[1, 2:4])
draw_box(ax, [ms, mh], [f"MSS\n(n = {len(ms)})", f"MSI-H\n(n = {len(mh)})"],
         "SERPING1 (z-score)", "TCGA MSI status", f"MSI-H {np.median(mh):.2f} vs MSS {np.median(ms):.2f}\nP = {p_tcga:.1e}",
         "d", [PROTECT, RISK])

ax = fig.add_subplot(gs[1, 4:6])
draw_box(ax, [pmmr, dmmr], [f"pMMR\n(n = {len(pmmr)})", f"dMMR\n(n = {len(dmmr)})"],
         "SERPING1 (expression)", "GSE39582 MMR status", f"dMMR {np.median(dmmr):.2f} vs pMMR {np.median(pmmr):.2f}\nP = {p_gse:.1e}",
         "e", [PROTECT, RISK])

fig.suptitle("SERPING1 expression, survival, and MSI status in colorectal cancer", fontsize=10, y=0.98)
save(fig, "Fig4_SERPING1_clinical")
print("n/events: TCGA %d/%d, GSE14333 %d/%d" % (len(t1), int(e1.sum()), len(t2), int(ev2.sum())))
