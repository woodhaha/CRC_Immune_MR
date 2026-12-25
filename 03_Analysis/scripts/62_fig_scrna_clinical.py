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
from matplotlib.lines import Line2D
from scipy import stats as sstats
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save, fmt_p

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

fig, axes = plt.subplots(2, 2, figsize=(8.2, 6.0),
                         gridspec_kw={"width_ratios": [1.15, 1.0], "height_ratios": [1.0, 0.92]})
fig.subplots_adjust(hspace=0.56, wspace=0.48, top=0.935, bottom=0.145, left=0.09, right=0.98)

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
    ax.bar(x + (i - 0.5) * 0.36, pct, 0.34, color=col, alpha=0.92, label=lvl,
           edgecolor="white", linewidth=0.4,
           yerr=[np.array(pct) - np.array(lo), np.array(hi) - np.array(pct)],
           error_kw=dict(ecolor=INK, lw=0.9, capsize=2.5, capthick=0.9), zorder=2)
    for xi, p, h in zip(x + (i - 0.5) * 0.36, pct, hi):
        ax.text(xi, h + 2.4, "%d%%" % round(p), ha="center", va="bottom", fontsize=6.8, color=INK)
ax.set_xticks(x)
ax.set_xticklabels(["%s\n%s / %s" % (LBL[c], format(ns_per[c][0], ","), format(ns_per[c][1], ","))
                    for c in CN], fontsize=6.6)
ax.set_ylabel("SERPING1-positive cells (%)", fontsize=8.0)
ax.set_ylim(0, 108)
ax.set_title("MMRd vs MMRp within each compartment", fontsize=8.5, pad=9)
ax.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
ax.legend(frameon=True, facecolor="white", edgecolor="#E2E5EA", framealpha=0.92,
          fontsize=6.8, loc="upper left", ncols=2, handlelength=1.1, columnspacing=0.8,
          handletextpad=0.4, borderpad=0.25)
panel_label(ax, "a", x=-0.15, y=1.15)

# ---- (b) crude vs stratified OR -----------------------------------------
ax = axes[0, 1]
rows_b = [("Crude (all cells pooled)", contr["MMRStatus"])]
rows_b += [(LBL[c] + " only", contr["MMR within " + c]) for c in CN]
y = np.arange(len(rows_b))[::-1]
ax.axhspan(y[0] - 0.44, y[0] + 0.44, color="#F4F6F9", lw=0, zorder=0)
for idx, (yi, (name, r)) in enumerate(zip(y, rows_b)):
    a, n1 = int(r["pos1"]), int(r["n1"]); b, n2 = int(r["pos2"]), int(r["n2"])
    lo, hi, or_ = woolf_ci(a, n1, b, n2)
    col = A_COL if or_ > 1 else B_COL
    ax.plot([lo, hi], [yi, yi], color=INK, lw=1.25, zorder=2)
    ax.plot(or_, yi, "D" if idx == 0 else "o", ms=5.8, color=col, mec="white", mew=0.55, zorder=3)
    ax.text(hi * 1.07, yi, "OR %.2f (%.2f–%.2f)" % (or_, lo, hi), fontsize=6.4, va="center", color=INK)
ax.axvline(1, color="#A8A8A8", ls="--", lw=0.9)
ax.set_xscale("log")
ax.set_xticks([0.6, 0.8, 1.0, 1.5, 2.0, 3.0])
ax.set_xticklabels(["0.6", "0.8", "1.0", "1.5", "2.0", "3.0"], fontsize=7.4)
ax.xaxis.set_minor_locator(plt.NullLocator())
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_xlim(0.55, 4.4)
ax.set_yticks(y); ax.set_yticklabels([n for n, _ in rows_b], fontsize=7.2)
ax.get_yticklabels()[0].set_fontweight("bold")
ax.tick_params(axis="y", length=0)
ax.set_xlabel("SERPING1-positive odds, MMRp / MMRd", fontsize=8.0)
# ponytail: was "Why the crude contrast is null" -- the pooled contrast is NOT null
# (Fisher P=0.017); it is a small same-direction effect that averages opposing
# compartment effects. Title must not overstate.
ax.set_title("Pooling averages opposing compartment effects", fontsize=8.4, pad=9)
ax.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
panel_label(ax, "b", x=-0.34, y=1.15)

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
        ax.barh(i, v, left=left, color=c, height=0.52, edgecolor="white", linewidth=0.45, zorder=2)
        if v > 6:
            ax.text(left + v / 2, i, "%.0f" % v, ha="center", va="center", fontsize=6.2, fontweight="bold",
                    color="white" if c not in ("#EDEDED", "#C6DBEF", "#B3CDE0", "#9EC7E8", "#7FB3D8") else INK)
        left += v
ax.set_yticks([0, 1]); ax.set_yticklabels(["MMRp", "MMRd"], fontsize=7.6)
ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 100); ax.set_xlabel("Cell composition (% of cells)", fontsize=8.0)
ax.set_title("Composition differs between MMR groups", fontsize=8.5, pad=9)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in pal],
          labels=cats, frameon=False, fontsize=6.0, ncol=5, loc="upper center",
          bbox_to_anchor=(0.5, -0.32), handlelength=0.95, columnspacing=0.9)
ax.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
panel_label(ax, "c", x=-0.15, y=1.15)

# ---- (d) paired patient tumour vs normal slopegraph + split raincloud ----
ax = axes[1, 1]
r = contr["SPECIMEN_TYPE"]
paired_rows = rd("gse178341_paired_tn.tsv")
by_layer = {}
for pr in paired_rows:
    by_layer.setdefault(pr["layer"], []).append(
        (float(pr["pct_normal"]), float(pr["pct_tumor"]))
    )

pts_all = by_layer["all cells"]
p_norm = np.array([a for a, _ in pts_all])
p_tum = np.array([b for _, b in pts_all])
n_up = int(np.sum(p_tum > p_norm))
w_all = sstats.wilcoxon(p_tum - p_norm)

# Compute compartment paired summaries for clean footer annotation
comp_stats = {}
for lyr in ("Epi", "Macro", "Fibro"):
    arr_n = np.array([a for a, _ in by_layer[lyr]])
    arr_t = np.array([b for _, b in by_layer[lyr]])
    comp_stats[lyr] = (int(np.sum(arr_t > arr_n)), len(arr_t),
                       float(sstats.wilcoxon(arr_t - arr_n).pvalue))

def _half_violin_pos(ax_, arr, pos, side=-1, width=0.26, col=A_COL, alpha=0.30):
    """Bounded half-violin (>=0) via reflection KDE."""
    lo, hi = 0.0, max(float(arr.max()) * 1.06, 1.0)
    grid = np.linspace(lo, hi, 160)
    reflected = np.concatenate([arr, -arr])
    dens = sstats.gaussian_kde(reflected)(grid) * 2.0
    dens = dens / dens.max() * width
    ax_.fill_betweenx(grid, pos, pos + side * dens, facecolor=col, alpha=alpha,
                      edgecolor="none", zorder=1.5)
    ax_.plot(pos + side * dens, grid, color=col, lw=0.85, alpha=0.85, zorder=2)

# Outward half-violins on left (Normal, x=0) and right (Tumour, x=1)
_half_violin_pos(ax, p_norm, 0.0, side=-1, width=0.26, col=A_COL, alpha=0.30)
_half_violin_pos(ax, p_tum, 1.0, side=+1, width=0.26, col=B_COL, alpha=0.30)

# Paired patient slope trajectories (27 rising in crimson, 9 falling in slate-blue)
x_l, x_r = 0.07, 0.93
for yn, yt in zip(p_norm, p_tum):
    is_up = yt > yn
    lcol = B_COL if is_up else A_COL
    ax.plot([x_l, x_r], [yn, yt], color=lcol, lw=0.78, alpha=0.36 if is_up else 0.44, zorder=2.2)
ax.scatter(np.full_like(p_norm, x_l), p_norm, s=11, color=A_COL, alpha=0.72,
           edgecolors="white", lw=0.3, zorder=3)
ax.scatter(np.full_like(p_tum, x_r), p_tum, s=11, color=B_COL, alpha=0.72,
           edgecolors="white", lw=0.3, zorder=3)

# Patient IQR bars + white-filled median circles + dashed median trajectory
med_n, med_t = float(np.median(p_norm)), float(np.median(p_tum))
q25_n, q75_n = np.percentile(p_norm, [25, 75])
q25_t, q75_t = np.percentile(p_tum, [25, 75])
ax.plot([0.0, 0.0], [q25_n, q75_n], color=A_COL, lw=3.0, solid_capstyle="round", zorder=4)
ax.plot([1.0, 1.0], [q25_t, q75_t], color=B_COL, lw=3.0, solid_capstyle="round", zorder=4)
ax.plot([0.0, 1.0], [med_n, med_t], color=INK, lw=1.35, ls="--", zorder=4.2)
ax.scatter([0.0], [med_n], s=32, color="white", edgecolors=A_COL, lw=1.4, zorder=5)
ax.scatter([1.0], [med_t], s=32, color="white", edgecolors=B_COL, lw=1.4, zorder=5)

# Pooled cell-level positivity markers (open diamonds, preserving exact 3.52% -> 6.60%)
pool_n, pool_t = float(r["pct2"]), float(r["pct1"])
ax.scatter([-0.08], [pool_n], s=26, marker="D", color=A_COL, edgecolors=INK, lw=0.7, zorder=5.5)
ax.scatter([1.08], [pool_t], s=26, marker="D", color=B_COL, edgecolors=INK, lw=0.7, zorder=5.5)

ax.set_xlim(-0.38, 1.38)
ax.set_ylim(-0.6, 31.2)
ax.set_xticks([0.0, 1.0])
ax.set_xticklabels([
    f"Adjacent normal\nmed {med_n:.2f}% · pool {pool_n:.2f}%",
    f"Tumour\nmed {med_t:.2f}% · pool {pool_t:.2f}%"
], fontsize=6.7)
ax.set_ylabel("SERPING1-positive cells (%)", fontsize=8.0)
ax.set_yticks([0, 5, 10, 15, 20, 25])
ax.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)

# Top summary badge in pure white headroom above max point (22.0%)
ax.text(0.50, 0.965,
        f"Paired n = {len(pts_all)}: {n_up}/{len(pts_all)} ↑ ({fmt_p(w_all.pvalue)})\n"
        f"Pooled cells: OR = {float(r['fisher_or']):.2f} ({format(int(r['n1']),',')} vs {format(int(r['n2']),',')})",
        transform=ax.transAxes, ha="center", va="top", fontsize=6.3, color=INK,
        linespacing=1.28,
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#E2E5EA", alpha=0.95))

# Legend + compartment paired validation strip symmetrically below x-axis (matches panel c!)
e_u, e_n, e_p = comp_stats["Epi"]
m_u, m_n, m_p = comp_stats["Macro"]
f_u, f_n, f_p = comp_stats["Fibro"]
ax.legend(handles=[
    Line2D([], [], marker="o", ls="--", color=INK, mfc="white", ms=4.5, lw=1.1, label="Patient median"),
    Line2D([], [], marker="D", ls="", color=INK, mfc="#888888", ms=4.2, label="Pooled cells"),
    Line2D([], [], ls="-", color=B_COL, lw=1.2, alpha=0.7, label=f"↑ ({n_up})"),
    Line2D([], [], ls="-", color=A_COL, lw=1.2, alpha=0.7, label=f"↓ ({len(pts_all)-n_up})"),
], loc="upper center", bbox_to_anchor=(0.50, -0.28), frameon=False,
   fontsize=5.9, ncol=4, columnspacing=0.8, handletextpad=0.35, handlelength=1.2)
ax.text(0.46, -0.46,
        f"Paired: Epi {e_u}/{e_n}↑ ({fmt_p(e_p)}) · Macro {m_u}/{m_n}↑ ({fmt_p(m_p)}) · Fibro {f_u}/{f_n} n.s.",
        transform=ax.transAxes, ha="center", va="top", fontsize=5.55, color="#4A5568")

gT, gN = groups[("SPECIMEN_TYPE", "T")], groups[("SPECIMEN_TYPE", "N")]
print("panel d: paired n=%d (%d up, Wilcoxon P=%.4g) | pooled OR=%s; UMI %.2f vs %.2f MWU P=%s"
      % (len(pts_all), n_up, w_all.pvalue, r["fisher_or"],
         float(gT["mean_umi_pos"]), float(gN["mean_umi_pos"]), r["p_mwu_umi"]))
ax.set_title("Paired patient & pooled tumour vs normal", fontsize=8.4, pad=9)
panel_label(ax, "d", x=-0.22, y=1.15)

save(fig, "Fig13_scrna_clinical_strat", target_width_mm=176.0)
print("plotted: crude OR %s | per-compartment ORs %s | T/N pct %s/%s"
      % (contr["MMRStatus"]["fisher_or"],
         {c: contr["MMR within " + c]["fisher_or"] for c in CN},
         contr["SPECIMEN_TYPE"]["pct1"], contr["SPECIMEN_TYPE"]["pct2"]))
