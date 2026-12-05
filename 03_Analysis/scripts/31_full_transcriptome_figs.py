#!/usr/bin/env python3
"""全转录组 eQTL MR volcano + manhattan（渐变配色，SERPING1/三显著基因高亮叠黑边）。"""
import csv, gzip
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.colors import Normalize
from matplotlib.cm import viridis, ScalarMappable

rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": 0.6,
                 "xtick.direction": "out", "ytick.direction": "out"})

BBOX = dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85)
ORANGE, BLUE, RED = "#E08214", "#2166AC", "#D73027"


def grad_colors(neglogp, pvals):
    vmax = max(neglogp) if neglogp else 1.0
    norm = Normalize(vmin=-np.log10(0.05), vmax=vmax)
    return [viridis(norm(y)) if p < 0.05 else "#C8C8C8" for y, p in zip(neglogp, pvals)]


def annotate_pt(ax, label, x, y, off, col, fw="normal"):
    ax.annotate(label, (x, y), textcoords="offset points", xytext=off,
                fontsize=6, fontweight=fw, color=col, clip_on=False, bbox=BBOX,
                arrowprops=dict(arrowstyle="-", linestyle="dashed", color=col, lw=0.5))


rows = [r for r in csv.DictReader(open("03_Analysis/data/full_transcriptome_mr_results.tsv"), delimiter="\t")
        if r["outcome"] == "CRC"]
for r in rows:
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
for r in rows:
    r["chr"], r["bp"] = best[r["gene"]][1], best[r["gene"]][2]

n = len(rows)
neglogp = [-np.log10(r["pval"]) for r in rows]
pvals = [r["pval"] for r in rows]
bonf = -np.log10(0.05 / n)
SIG = {"PPP1R21", "LAMC1", "TMEM258"}

# ---- Volcano ----
fig, ax = plt.subplots(figsize=(3.4, 3.2))
x = [r["b_mr"] for r in rows]
ax.scatter(x, neglogp, s=3, c=grad_colors(neglogp, pvals), linewidths=0, alpha=0.8, rasterized=True)
hl = [(r, x[i], neglogp[i]) for i, r in enumerate(rows) if r["gene"] == "SERPING1" or r["gene"] in SIG]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=22,
           c=[ORANGE if h[0]["gene"] == "SERPING1" else RED for h in hl],
           edgecolors="black", linewidths=0.5, zorder=5)
ax.axhline(bonf, color="red", lw=0.7, ls="--", alpha=0.7)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.7, ls="--", alpha=0.7)
ax.text(min(x) + 0.02, bonf + 0.4, "Bonferroni", color="red", fontsize=6)
ax.text(min(x) + 0.02, -np.log10(0.05) + 0.4, "P < 0.05", color=BLUE, fontsize=6)
ax.set_ylim(0, max(neglogp) * 1.18)
SIG_OFF = {"PPP1R21": (4, 3), "LAMC1": (4, -14), "TMEM258": (4, -28)}
for r in rows:
    if r["gene"] == "SERPING1":
        annotate_pt(ax, "SERPING1", r["b_mr"], -np.log10(r["pval"]), (3, 3), ORANGE, "bold")
    elif r["gene"] in SIG:
        annotate_pt(ax, r["gene"], r["b_mr"], -np.log10(r["pval"]), SIG_OFF[r["gene"]], RED)
ax.set_xlabel("log(OR) [cis-eQTL → CRC]")
ax.set_ylabel("$-\log_{10}(P)$")
ax.set_title("Transcriptome-wide MR (eQTLGen, n = %d)" % n, fontsize=8)
plt.tight_layout()
sm = ScalarMappable(norm=Normalize(vmin=-np.log10(0.05), vmax=max(neglogp)), cmap=viridis)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, shrink=0.75, pad=0.03)
cbar.set_label("$-\log_{10}(P)$", fontsize=6)
cbar.ax.tick_params(labelsize=5)
plt.savefig("03_Analysis/figures/Fig_full_transcriptome_volcano.png", dpi=300)
plt.savefig("03_Analysis/figures/Fig_full_transcriptome_volcano.pdf")
plt.close()
print("transcriptome volcano 已出")

# ---- Manhattan ----
fig, ax = plt.subplots(figsize=(7.2, 3.0))
chrs = sorted(set(r["chr"] for r in rows))
chroff = {}
cum = 0
for c in chrs:
    chroff[c] = cum; cum += 1
xpos = [chroff[r["chr"]] + (r["bp"] / 250e6) for r in rows]
ax.scatter(xpos, neglogp, s=2, c=grad_colors(neglogp, pvals), linewidths=0, alpha=0.75, rasterized=True)
hl = [(r, xpos[i], neglogp[i]) for i, r in enumerate(rows) if r["gene"] == "SERPING1" or r["gene"] in SIG]
ax.scatter([h[1] for h in hl], [h[2] for h in hl], s=18,
           c=[ORANGE if h[0]["gene"] == "SERPING1" else RED for h in hl],
           edgecolors="black", linewidths=0.5, zorder=5)
ax.axhline(bonf, color="red", lw=0.7, ls="--", alpha=0.7)
ax.axhline(-np.log10(0.05), color=BLUE, lw=0.7, ls="--", alpha=0.7)
ax.set_xticks([chroff[c] + 0.5 for c in chrs])
ax.set_xticklabels([str(c) for c in chrs], fontsize=6)
ax.set_xlabel("Chromosome")
ax.set_ylabel("$-\log_{10}(P)$")
ax.set_title("Transcriptome-wide MR: cis-eQTL → CRC", fontsize=8)
ax.set_ylim(0, max(neglogp) * 1.18)
MAN_OFF = {"SERPING1": (4, 4), "PPP1R21": (4, 3), "LAMC1": (4, -14), "TMEM258": (4, -26)}
for i, r in enumerate(rows):
    if r["gene"] == "SERPING1":
        annotate_pt(ax, "SERPING1", xpos[i], -np.log10(r["pval"]), MAN_OFF["SERPING1"], ORANGE, "bold")
    elif r["gene"] in SIG:
        annotate_pt(ax, r["gene"], xpos[i], -np.log10(r["pval"]), MAN_OFF[r["gene"]], RED)
plt.tight_layout()
sm = ScalarMappable(norm=Normalize(vmin=-np.log10(0.05), vmax=max(neglogp)), cmap=viridis)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, shrink=0.75, pad=0.03)
cbar.set_label("$-\log_{10}(P)$", fontsize=6)
cbar.ax.tick_params(labelsize=5)
plt.savefig("03_Analysis/figures/Fig_full_transcriptome_manhattan.png", dpi=300)
plt.savefig("03_Analysis/figures/Fig_full_transcriptome_manhattan.pdf")
plt.close()
print("transcriptome manhattan 已出")
