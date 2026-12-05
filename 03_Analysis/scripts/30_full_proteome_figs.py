#!/usr/bin/env python3
"""全蛋白组 MR volcano + manhattan（渐变配色，SERPING1/ALDH2 高亮叠黑边）。"""
import csv, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.colors import Normalize
from matplotlib.cm import viridis, ScalarMappable

rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.linewidth": 0.6,
    "xtick.direction": "out", "ytick.direction": "out",
})

BBOX = dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85)
ORANGE, BLUE = "#E08214", "#2166AC"


def grad_colors(neglogp, pvals):
    vmax = max(neglogp) if neglogp else 1.0
    norm = Normalize(vmin=-np.log10(0.05), vmax=vmax)
    return [viridis(norm(y)) if p < 0.05 else "#C8C8C8" for y, p in zip(neglogp, pvals)]


def annotate_pt(ax, label, x, y, off, col, fw="normal"):
    ax.annotate(label, (x, y), textcoords="offset points", xytext=off,
                fontsize=7, fontweight=fw, color=col, clip_on=False, bbox=BBOX,
                arrowprops=dict(arrowstyle="-", linestyle="dashed", color=col, lw=0.5))


rows = list(csv.DictReader(open("03_Analysis/data/full_proteome_mr_results.tsv"), delimiter="\t"))
for r in rows:
    m = re.match(r"chr(\d+):(\d+):", r["snp"])
    r["chr"] = int(m.group(1)); r["bp"] = int(m.group(2))
    r["b_mr"] = float(r["b_mr"]); r["pval"] = float(r["pval"]); r["fdr"] = float(r["fdr"])
best = {}
for r in rows:
    if r["protein"] not in best or r["pval"] < best[r["protein"]]["pval"]:
        best[r["protein"]] = r
prots = list(best.values())
n = len(prots)
print(f"去重后蛋白数: {n}")

neglogp = [-np.log10(r["pval"]) for r in prots]
pvals = [r["pval"] for r in prots]
bonf = -np.log10(0.05 / n)

# ---- Volcano ----
fig, ax = plt.subplots(figsize=(3.4, 3.2))
x = [r["b_mr"] for r in prots]
ax.scatter(x, neglogp, s=6, c=grad_colors(neglogp, pvals), linewidths=0, alpha=0.85, rasterized=True)
hl = [(r, x[i], neglogp[i]) for i, r in enumerate(prots) if r["protein"] in ("ALDH2", "SERPING1")]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=28,
           c=[BLUE if h[0]["protein"] == "ALDH2" else ORANGE for h in hl],
           edgecolors="black", linewidths=0.5, zorder=5)
ax.axhline(bonf, color="red", lw=0.7, ls="--", alpha=0.7)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.7, ls="--", alpha=0.7)
ax.text(min(x) + 0.02, bonf + 0.4, "Bonferroni", color="red", fontsize=6)
ax.text(min(x) + 0.02, -np.log10(0.05) + 0.4, "P < 0.05", color=BLUE, fontsize=6)
ax.set_ylim(0, max(neglogp) * 1.18)
for r in prots:
    if r["protein"] == "ALDH2":
        annotate_pt(ax, "ALDH2", r["b_mr"], -np.log10(r["pval"]), (4, -10), BLUE, "bold")
    elif r["protein"] == "SERPING1":
        annotate_pt(ax, "SERPING1", r["b_mr"], -np.log10(r["pval"]), (4, 4), ORANGE, "bold")
ax.set_xlabel("log(OR) [cis-pQTL → CRC]")
ax.set_ylabel("$-\log_{10}(P)$")
ax.set_title("Proteome-wide MR (CKB cis-pQTL, n = %d)" % n, fontsize=8)
plt.tight_layout()
sm = ScalarMappable(norm=Normalize(vmin=-np.log10(0.05), vmax=max(neglogp)), cmap=viridis)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, shrink=0.75, pad=0.03)
cbar.set_label("$-\log_{10}(P)$", fontsize=6)
cbar.ax.tick_params(labelsize=5)
plt.savefig("03_Analysis/figures/Fig_full_proteome_volcano.png", dpi=300)
plt.savefig("03_Analysis/figures/Fig_full_proteome_volcano.pdf")
plt.close()
print("volcano 已出")

# ---- Manhattan ----
fig, ax = plt.subplots(figsize=(7.2, 3.0))
chrs = sorted(set(r["chr"] for r in prots))
chroff = {}
cum = 0
for c in chrs:
    chroff[c] = cum
    cum += 1
xpos = [chroff[r["chr"]] + (r["bp"] / 250e6) for r in prots]
ax.scatter(xpos, neglogp, s=4, c=grad_colors(neglogp, pvals), linewidths=0, alpha=0.85, rasterized=True)
hl = [(r, xpos[i], neglogp[i]) for i, r in enumerate(prots) if r["protein"] in ("ALDH2", "SERPING1")]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=24,
           c=[BLUE if h[0]["protein"] == "ALDH2" else ORANGE for h in hl],
           edgecolors="black", linewidths=0.5, zorder=5)
ax.axhline(bonf, color="red", lw=0.7, ls="--", alpha=0.7)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.7, ls="--", alpha=0.7)
ax.set_xticks([chroff[c] + 0.5 for c in chrs])
ax.set_xticklabels([str(c) for c in chrs], fontsize=6)
ax.set_xlabel("Chromosome")
ax.set_ylabel("$-\log_{10}(P)$")
ax.set_title("Proteome-wide MR: cis-pQTL → CRC", fontsize=8)
ax.set_ylim(0, max(neglogp) * 1.18)
for i, r in enumerate(prots):
    if r["protein"] == "ALDH2":
        annotate_pt(ax, "ALDH2", xpos[i], -np.log10(r["pval"]), (4, -10), BLUE, "bold")
    elif r["protein"] == "SERPING1":
        annotate_pt(ax, "SERPING1", xpos[i], -np.log10(r["pval"]), (4, -8), ORANGE, "bold")
plt.tight_layout()
sm = ScalarMappable(norm=Normalize(vmin=-np.log10(0.05), vmax=max(neglogp)), cmap=viridis)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, shrink=0.75, pad=0.03)
cbar.set_label("$-\log_{10}(P)$", fontsize=6)
cbar.ax.tick_params(labelsize=5)
plt.savefig("03_Analysis/figures/Fig_full_proteome_manhattan.png", dpi=300)
plt.savefig("03_Analysis/figures/Fig_full_proteome_manhattan.pdf")
plt.close()
print("manhattan 已出")
