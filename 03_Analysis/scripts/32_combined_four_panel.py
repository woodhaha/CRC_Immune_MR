#!/usr/bin/env python3
"""四合一多面板图（渐变配色版）：全蛋白组/全转录组 volcano+manhattan。
散点按 -log10(P) 用 viridis 渐变（越显著越亮），NS 灰；高亮基因叠黑边。
"""
import csv, re, gzip
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import panel_label, save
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

BBOX = dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85)
ORANGE, BLUE, RED = "#E08214", "#2166AC", "#D73027"


def grad_colors(neglogp, pvals, vmax=None):
    """显著点（P<0.05）按 -log10(P) viridis 渐变；NS 浅灰。统一 vmax 使共享 colorbar 可比。"""
    vmax = vmax or (max(neglogp) if neglogp else 1.0)
    norm = Normalize(vmin=-np.log10(0.05), vmax=vmax)
    cols = []
    for y, p in zip(neglogp, pvals):
        cols.append(viridis(norm(y)) if p < 0.05 else "#C8C8C8")
    return cols


def annotate_pt(ax, label, x, y, off, col, fw="normal"):
    ax.annotate(label, (x, y), textcoords="offset points", xytext=off,
                fontsize=7, fontweight=fw, color=col, clip_on=False, bbox=BBOX,
                arrowprops=dict(arrowstyle="-", linestyle="dashed", color=col, lw=0.5))


# ---------- 全蛋白组（1,069 去重 aptamers / 931 独立蛋白）----------
prows = list(csv.DictReader(open("03_Analysis/data/full_proteome_mr_results.tsv"), delimiter="\t"))
for r in prows:
    m = re.match(r"chr(\d+):(\d+):", r["snp"])
    r["chr"] = int(m.group(1)); r["bp"] = int(m.group(2))
    r["b_mr"] = float(r["b_mr"]); r["pval"] = float(r["pval"]); r["fdr"] = float(r["fdr"])
n_unique_prots = len({r["protein"] for r in prows})
prots = prows
p_neglogp = [-np.log10(r["pval"]) for r in prots]
p_pvals = [r["pval"] for r in prots]
p_bonf = -np.log10(0.05 / len(prots))

# ---------- 全转录组 ----------
trows = [r for r in csv.DictReader(open("03_Analysis/data/full_transcriptome_mr_results.tsv"), delimiter="\t")
         if r["outcome"] == "CRC"]
for r in trows:
    r["b_mr"] = float(r["beta_mr"]); r["pval"] = float(r["pval"]); r["fdr"] = float(r["fdr"])
print("重扫 eQTLGen 取 chr/pos ...")
best = {}
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        g = p[ix["GeneSymbol"]]
        ch, pos = int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))
        if ch == 6 and 28500000 <= pos <= 33500000:
            continue
        pv = float(p[ix["Pvalue"]])
        if g not in best or pv < best[g][0]:
            best[g] = (pv, ch, pos)
for r in trows:
    r["chr"], r["bp"] = best[r["gene"]][1], best[r["gene"]][2]
t_neglogp = [-np.log10(r["pval"]) for r in trows]
t_pvals = [r["pval"] for r in trows]
t_bonf = -np.log10(0.05 / len(trows))
SIG = {"PPP1R21", "LAMC1", "TMEM258"}
P_VMAX = max(p_neglogp)
T_VMAX = max(t_neglogp)


def manhattan_x(items):
    chrs = sorted(set(r["chr"] for r in items))
    chroff = {}; cum = 0
    for c in chrs:
        chroff[c] = cum; cum += 1
    return [chroff[r["chr"]] + r["bp"] / 250e6 for r in items], chrs, chroff


fig = plt.figure(figsize=(9.8, 6.9))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.82], hspace=0.46, wspace=0.32,
                      left=0.075, right=0.96, top=0.93, bottom=0.08)

SHOW_CHRS = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 22}

# (a) 全蛋白组 volcano
ax = fig.add_subplot(gs[0, 0])
x = [r["b_mr"] for r in prots]
ax.scatter(x, p_neglogp, s=6, c=grad_colors(p_neglogp, p_pvals, P_VMAX), linewidths=0, alpha=0.85, rasterized=True)
hl = [(r, x[i], p_neglogp[i]) for i, r in enumerate(prots) if r["protein"] in ("ALDH2", "SERPING1")]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=30,
           c=[BLUE if h[0]["protein"] == "ALDH2" else ORANGE for h in hl],
           edgecolors="black", linewidths=0.55, zorder=5)
ax.axhline(p_bonf, color="red", lw=0.65, ls="--", alpha=0.75)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.65, ls="--", alpha=0.75)
ax.set_ylim(0, max(p_neglogp) * 1.18)
for r in prots:
    if r["protein"] == "ALDH2":
        annotate_pt(ax, "ALDH2", r["b_mr"], -np.log10(r["pval"]), (6, -8), BLUE, "bold")
    elif r["protein"] == "SERPING1":
        if r["b_mr"] > 0:
            annotate_pt(ax, "SERPING1\n(13710.6)", r["b_mr"], -np.log10(r["pval"]), (8, 6), ORANGE, "bold")
        else:
            annotate_pt(ax, "SERPING1\n(4479.14)", r["b_mr"], -np.log10(r["pval"]), (-54, 6), ORANGE, "bold")
ax.set_xlabel("log(OR) [cis-pQTL → CRC]")
ax.set_ylabel(r"$-\log_{10}(P)$")
ax.grid(axis="y", color="#ECECEC", lw=0.5, zorder=0); ax.set_axisbelow(True)
panel_label(ax, "a", x=-0.24, y=1.13)
ax.set_title("Proteome-wide MR (1,069 apt.)", fontsize=8.3, pad=9)

# (b) 全蛋白组 manhattan
ax = fig.add_subplot(gs[0, 1])
xpos, chrs, chroff = manhattan_x(prots)
ax.scatter(xpos, p_neglogp, s=5, c=grad_colors(p_neglogp, p_pvals, P_VMAX), linewidths=0, alpha=0.85, rasterized=True)
hl = [(r, xpos[i], p_neglogp[i]) for i, r in enumerate(prots) if r["protein"] in ("ALDH2", "SERPING1")]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=26,
           c=[BLUE if h[0]["protein"] == "ALDH2" else ORANGE for h in hl],
           edgecolors="black", linewidths=0.55, zorder=5)
ax.axhline(p_bonf, color="red", lw=0.65, ls="--", alpha=0.75)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.65, ls="--", alpha=0.75)
ax.set_ylim(0, max(p_neglogp) * 1.18)
ax.set_xticks([chroff[c] + 0.5 for c in chrs if c in SHOW_CHRS])
ax.set_xticklabels([str(c) for c in chrs if c in SHOW_CHRS], fontsize=6.8)
ax.set_xlabel("Chromosome"); ax.set_ylabel(r"$-\log_{10}(P)$")
ax.grid(axis="y", color="#ECECEC", lw=0.5, zorder=0); ax.set_axisbelow(True)
for i, r in enumerate(prots):
    if r["protein"] == "ALDH2":
        annotate_pt(ax, "ALDH2", xpos[i], -np.log10(r["pval"]), (7, -6), BLUE, "bold")
    elif r["protein"] == "SERPING1" and r["b_mr"] > 0:
        annotate_pt(ax, "SERPING1 (2 apt.)", xpos[i], -np.log10(r["pval"]), (7, -6), ORANGE, "bold")
panel_label(ax, "b", x=-0.12, y=1.13)
ax.set_title("Proteome-wide MR: Manhattan", fontsize=8.6, pad=9)

# (c) 全转录组 volcano
ax = fig.add_subplot(gs[1, 0])
x = [r["b_mr"] for r in trows]
ax.scatter(x, t_neglogp, s=3, c=grad_colors(t_neglogp, t_pvals, T_VMAX), linewidths=0, alpha=0.8, rasterized=True)
hl = [(r, x[i], t_neglogp[i]) for i, r in enumerate(trows) if r["gene"] == "SERPING1" or r["gene"] in SIG]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=24,
           c=[ORANGE if h[0]["gene"] == "SERPING1" else RED for h in hl],
           edgecolors="black", linewidths=0.55, zorder=5)
ax.axhline(t_bonf, color="red", lw=0.65, ls="--", alpha=0.75)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.65, ls="--", alpha=0.75)
ax.set_ylim(0, max(t_neglogp) * 1.22)
SIG_OFF = {"PPP1R21": (-48, 8), "LAMC1": (10, 8), "TMEM258": (-52, -16)}
for r in trows:
    if r["gene"] == "SERPING1":
        annotate_pt(ax, "SERPING1", r["b_mr"], -np.log10(r["pval"]), (10, -2), ORANGE, "bold")
    elif r["gene"] in SIG:
        annotate_pt(ax, r["gene"], r["b_mr"], -np.log10(r["pval"]), SIG_OFF[r["gene"]], RED)
ax.set_xlabel("log(OR) [cis-eQTL → CRC]")
ax.set_ylabel(r"$-\log_{10}(P)$")
ax.grid(axis="y", color="#ECECEC", lw=0.5, zorder=0); ax.set_axisbelow(True)
panel_label(ax, "c", x=-0.24, y=1.13)
ax.set_title("Transcriptome-wide MR", fontsize=8.6, pad=9)

# (d) 全转录组 manhattan
ax = fig.add_subplot(gs[1, 1])
xpos, chrs, chroff = manhattan_x(trows)
ax.scatter(xpos, t_neglogp, s=2.5, c=grad_colors(t_neglogp, t_pvals, T_VMAX), linewidths=0, alpha=0.78, rasterized=True)
hl = [(r, xpos[i], t_neglogp[i]) for i, r in enumerate(trows) if r["gene"] == "SERPING1" or r["gene"] in SIG]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=22,
           c=[ORANGE if h[0]["gene"] == "SERPING1" else RED for h in hl],
           edgecolors="black", linewidths=0.55, zorder=5)
ax.axhline(t_bonf, color="red", lw=0.65, ls="--", alpha=0.75)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.65, ls="--", alpha=0.75)
ax.set_ylim(0, max(t_neglogp) * 1.22)
ax.set_xticks([chroff[c] + 0.5 for c in chrs if c in SHOW_CHRS])
ax.set_xticklabels([str(c) for c in chrs if c in SHOW_CHRS], fontsize=6.8)
ax.set_xlabel("Chromosome"); ax.set_ylabel(r"$-\log_{10}(P)$")
ax.grid(axis="y", color="#ECECEC", lw=0.5, zorder=0); ax.set_axisbelow(True)
MAN_OFF = {"PPP1R21": (10, 7), "LAMC1": (10, -14), "TMEM258": (10, 6), "SERPING1": (10, -10)}
for i, r in enumerate(trows):
    if r["gene"] == "SERPING1":
        annotate_pt(ax, "SERPING1", xpos[i], -np.log10(r["pval"]), MAN_OFF["SERPING1"], ORANGE, "bold")
    elif r["gene"] in SIG:
        annotate_pt(ax, r["gene"], xpos[i], -np.log10(r["pval"]), MAN_OFF[r["gene"]], RED)
panel_label(ax, "d", x=-0.12, y=1.13)
ax.set_title("Transcriptome-wide MR: Manhattan", fontsize=8.6, pad=9)

# 每个面板各配一个 colorbar（蛋白组行 vmax=P_VMAX，转录组行 vmax=T_VMAX）
for ax_panel, vmax, tag in [(fig.axes[0], P_VMAX, "proteome"),
                            (fig.axes[1], P_VMAX, "proteome"),
                            (fig.axes[2], T_VMAX, "transcriptome"),
                            (fig.axes[3], T_VMAX, "transcriptome")]:
    sm = ScalarMappable(norm=Normalize(vmin=-np.log10(0.05), vmax=vmax), cmap=viridis)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax_panel, shrink=0.78, pad=0.025, aspect=32)
    cbar.set_label(r"$-\log_{10}(P)$", fontsize=7.5)
    cbar.ax.tick_params(labelsize=6.5)
save(fig, "Fig8_proteome_transcriptome", target_width_mm=180.0)
print("四合一图（渐变配色）已出")
