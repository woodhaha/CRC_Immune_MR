#!/usr/bin/env python3
"""Fig — 单细胞 SERPING1 × MMR / 肿瘤-癌旁（GSE178341, 370,115 cells, multi-ethnic predominantly White US cohort）。

全部数值从 61_scRNA_clinical_strat.py 落盘的三个 tsv 读，脚本里不打任何统计常量。
CI 由计数现算：阳性率用 Wilson，log(OR) 用 Woolf。

(a) 各细胞大类里 SERPING1 阳性细胞占比，MMRp vs MMRd
(b) 粗对比 vs 分层对比的 Fisher OR（MMRp/MMRd），把 Simpson 反转摊开
(c) MMRp / MMRd 两组的细胞组成 —— (b) 里粗对比为何接近 1 的原因
(d) 肿瘤 vs 癌旁的阳性率与阳性细胞内 UMI

注意：统计单位是细胞，不是患者，P 值受伪重复放大，只用于排序描述。
"""
import csv, os, sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

DATA = "03_Analysis/data/"
INK, GRID = C["ink"], "#ECECEC"
A_COL, B_COL = C["protect"], C["risk"]      # MMRp / MMRd  (also normal / tumor in d)


def rd(fn):
    return list(csv.DictReader(open(DATA + fn), delimiter="\t"))


groups = {(r["stratum"], r["level"]): r for r in rd("gse178341_serping1_groups.tsv")}
contr = {r["stratum"]: r for r in rd("gse178341_serping1_contrasts.tsv")}
comp_rows = rd("gse178341_serping1_composition.tsv")


def wilson(k, n, z=1.96):
    """阳性率 95% CI。"""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def woolf_ci(a, n1, b, n2):
    """log-OR 的 Woolf 95% CI，返回 (lo, hi) 的 OR 尺度。"""
    e = [x for x in (a, n1 - a, b, n2 - b) if x == 0]
    if e:
        a_, b_ = a + 0.5, b + 0.5
        se = np.sqrt(1 / a_ + 1 / (n1 - a) + 1 / b_ + 1 / (n2 - b))
    else:
        se = np.sqrt(1 / a + 1 / (n1 - a) + 1 / b + 1 / (n2 - b))
    or_ = (a / (n1 - a)) / (b / (n2 - b))
    lo, hi = np.log(or_) - 1.96 * se, np.log(or_) + 1.96 * se
    return np.exp(lo), np.exp(hi), or_


CN = ("Epi", "Macro", "Fibro", "Endo")
LBL = {"Epi": "Tumour epithelium", "Macro": "Macrophage", "Fibro": "Fibroblast", "Endo": "Endothelial"}

fig, axes = plt.subplots(2, 2, figsize=(8.5, 6.1),
                         gridspec_kw={"width_ratios": [1.15, 1.0], "height_ratios": [1.0, 0.95]})
fig.subplots_adjust(hspace=0.52, wspace=0.42, top=0.9, bottom=0.09, left=0.09, right=0.98)

# ---- (a) positivity by compartment --------------------------------------
ax = axes[0, 0]
x = np.arange(len(CN))
ns_per = {cn: (int(groups[("MMR within " + cn, "MMRp")]["n_cells"]),
               int(groups[("MMR within " + cn, "MMRd")]["n_cells"])) for cn in CN}
for i, (lvl, col) in enumerate((("MMRp", A_COL), ("MMRd", B_COL))):
    pct, lo, hi = [], [], []
    for cn in CN:
        r = groups[("MMR within " + cn, lvl)]
        k, n = int(r["n_pos"]), int(r["n_cells"])
        w = wilson(k, n)
        pct.append(100.0 * k / n); lo.append(100.0 * w[0]); hi.append(100.0 * w[1])
    ax.bar(x + (i - 0.5) * 0.36, pct, 0.34, color=col, alpha=0.9, label=lvl,
           yerr=[np.array(pct) - np.array(lo), np.array(hi) - np.array(pct)],
           error_kw=dict(ecolor=INK, lw=0.9, capsize=2.5, capthick=0.9), zorder=2)
    for xi, p in zip(x + (i - 0.5) * 0.36, pct):
        ax.text(xi, p + 2.5, "%d%%" % round(p), ha="center", fontsize=6.5, color=INK)
ax.set_xticks(x)
ax.set_xticklabels(["%s\n%s / %s" % (LBL[c], format(ns_per[c][0], ","), format(ns_per[c][1], ","))
                    for c in CN], fontsize=6.2)
ax.set_ylabel("SERPING1-positive cells (%)")
ax.set_ylim(0, 96)
ax.set_title("MMRd vs MMRp within each compartment", fontsize=8.5)
ax.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=7, loc="upper left", ncols=2)
panel_label(ax, "a")

# ---- (b) crude vs stratified OR -----------------------------------------
ax = axes[0, 1]
rows_b = [("Crude (all cells pooled)", contr["MMRStatus"])]
rows_b += [(LBL[c] + " only", contr["MMR within " + c]) for c in CN]
y = np.arange(len(rows_b))[::-1]
for yi, (name, r) in zip(y, rows_b):
    a, n1 = int(r["pos1"]), int(r["n1"]); b, n2 = int(r["pos2"]), int(r["n2"])
    lo, hi, or_ = woolf_ci(a, n1, b, n2)
    col = A_COL if or_ > 1 else B_COL
    ax.plot([lo, hi], [yi, yi], color=INK, lw=1.1, zorder=2)
    ax.plot(or_, yi, "o", ms=6, color=col, zorder=3)
    ax.text(hi * 1.06, yi, "OR %.2f (%.2f–%.2f)" % (or_, lo, hi), fontsize=6, va="center", color=INK)
ax.axvline(1, color="#B0B0B0", ls="--", lw=0.9)
ax.set_xscale("log")
ax.set_xticks([0.6, 0.8, 1.0, 1.5, 2.0, 3.0])
ax.set_xticklabels(["0.6", "0.8", "1.0", "1.5", "2.0", "3.0"])
ax.set_xlim(0.55, 3.4)
ax.set_yticks(y); ax.set_yticklabels([n for n, _ in rows_b], fontsize=7)
ax.set_xlabel("SERPING1-positive odds, MMRp / MMRd")
# ponytail: was "Why the crude contrast is null" -- the pooled contrast is NOT null
# (Fisher P=0.017); it is a small same-direction effect that averages opposing
# compartment effects. Title must not overstate.
ax.set_title("Pooling averages opposing compartment effects", fontsize=8.5)
ax.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
panel_label(ax, "b")

# ---- (c) composition ----------------------------------------------------
ax = axes[1, 0]
share = {r["mmr"]: {} for r in comp_rows}
for r in comp_rows:
    share[r["mmr"]][r["compartment"]] = float(r["pct_of_pool"])
cats = ["Epi", "TCD8", "TCD4", "Macro", "Mono", "B", "Plasma", "Endo", "Fibro", "other"]
pal = ["#4A4A4A", "#4575B4", "#7FB3D8", "#E08214", "#9EC7E8", "#B3CDE0", "#C6DBEF",
       "#35978F", "#F4A582", "#EDEDED"]
for i, lvl in enumerate(("MMRp", "MMRd")):
    d = dict(share[lvl])
    vals = [d.get(c, 0) for c in cats[:-1]]
    vals.append(max(0.0, 100.0 - sum(vals)))
    left = 0
    for v, c in zip(vals, pal):
        ax.barh(i, v, left=left, color=c, height=0.5, edgecolor="white", linewidth=0.4, zorder=2)
        if v > 6:
            ax.text(left + v / 2, i, "%.0f" % v, ha="center", va="center", fontsize=5.8,
                    color="white" if c not in ("#EDEDED", "#C6DBEF", "#B3CDE0", "#9EC7E8", "#7FB3D8") else INK)
        left += v
ax.set_yticks([0, 1]); ax.set_yticklabels(["MMRp", "MMRd"], fontsize=7.5)
ax.set_xlim(0, 100); ax.set_xlabel("cell composition (% of cells)")
ax.set_title("Composition differs between MMR groups", fontsize=8.5)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in pal],
          labels=cats, frameon=False, fontsize=5.6, ncol=5, loc="lower center",
          bbox_to_anchor=(0.5, -0.62), handlelength=0.9)
ax.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
panel_label(ax, "c")

# ---- (d) tumour vs normal ----------------------------------------------
ax = axes[1, 1]
r = contr["SPECIMEN_TYPE"]
tick = []
for i, (lvl, key, pkey, nkey, col) in enumerate((("T", "pct1", "pos1", "n1", B_COL),
                                                 ("N", "pct2", "pos2", "n2", A_COL))):
    k, n = int(r[pkey]), int(r[nkey])
    w = wilson(k, n)
    ax.bar(i, float(r[key]), 0.5, color=col, alpha=0.9, zorder=2,
           yerr=[[float(r[key]) - 100 * w[0]], [100 * w[1] - float(r[key])]],
           error_kw=dict(ecolor=INK, lw=1.0, capsize=3, capthick=1.0))
    ax.text(i, float(r[key]) + 0.35, "%.2f%%" % float(r[key]), ha="center", fontsize=7, color=INK)
    tick.append("%s\nn=%s" % ("Tumour" if lvl == "T" else "Adjacent normal", format(n, ",")))
ax.set_xticks([0, 1]); ax.set_xticklabels(tick, fontsize=6.8)
ax.set_ylabel("SERPING1-positive cells (%)")
ax.set_ylim(0, max(float(r["pct1"]), float(r["pct2"])) * 1.32)
gT, gN = groups[("SPECIMEN_TYPE", "T")], groups[("SPECIMEN_TYPE", "N")]
# ponytail: title kept short on purpose -- a two-line stat title ran under the
# panel letter and collided. The statistics live in the Figure 7 caption instead.
print("panel d: positivity Fisher OR=%s; UMI among positive %.2f vs %.2f MWU P=%s"
      % (r["fisher_or"], float(gT["mean_umi_pos"]), float(gN["mean_umi_pos"]), r["p_mwu_umi"]))
ax.set_title("SERPING1-positive fraction: tumour vs normal", fontsize=8.5)
ax.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
panel_label(ax, "d")

fig.suptitle("Single-cell SERPING1 across MMR status and tumour vs normal (GSE178341)",
             fontsize=10, y=0.98)
save(fig, "Fig13_scrna_clinical_strat")
print("plotted: crude OR %s | per-compartment ORs %s | T/N pct %s/%s"
      % (contr["MMRStatus"]["fisher_or"],
         {c: contr["MMR within " + c]["fisher_or"] for c in CN},
         contr["SPECIMEN_TYPE"]["pct1"], contr["SPECIMEN_TYPE"]["pct2"]))
