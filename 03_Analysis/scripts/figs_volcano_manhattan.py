#!/usr/bin/env python3
"""Fig S4 (volcano) + Fig S5 (Manhattan) — publication-grade styling."""
import csv, os, sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

DATA = "03_Analysis/data"

def load_mr():
    genes, beta, p, fdr = [], [], [], []
    with open(f"{DATA}/mr_results.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["outcome"] == "CRC":
                genes.append(r["gene"]); beta.append(float(r["beta_mr"]))
                p.append(float(r["pval"])); fdr.append(float(r["fdr"]))
    return np.array(genes), np.array(beta), np.array(p), np.array(fdr)

BONF = -np.log10(0.05 / 168)  # Bonferroni threshold

# ---------- Fig S4: volcano (direction-coded, symmetric) ----------
def fig_s4_volcano():
    genes, beta, p, fdr = load_mr()
    lp = -np.log10(p)
    sig = fdr < 0.05
    nom = (~sig) & (p < 0.05)
    risk = beta > 0

    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    # background (non-significant, direction-coded but muted)
    ax.scatter(beta[~sig & ~nom & risk], lp[~sig & ~nom & risk], s=16, c=C["risk"], alpha=0.18,
               edgecolors="none", zorder=1)
    ax.scatter(beta[~sig & ~nom & ~risk], lp[~sig & ~nom & ~risk], s=16, c=C["protect"], alpha=0.18,
               edgecolors="none", zorder=1)
    # nominal (direction-coded, more prominent)
    ax.scatter(beta[nom & risk], lp[nom & risk], s=30, c=C["risk"], alpha=0.7,
               edgecolors="none", zorder=2)
    ax.scatter(beta[nom & ~risk], lp[nom & ~risk], s=30, c=C["protect"], alpha=0.7,
               edgecolors="none", zorder=2)
    # FDR-significant (SERPING1): red diamond
    ax.scatter(beta[sig], lp[sig], s=150, marker="D", c=C["risk"], edgecolors=C["ink"],
               linewidths=1.2, zorder=4)
    # labels: SERPING1 + top nominal complement genes
    for gname, color in [("SERPING1", C["risk"]), ("C8G", C["protect"]), ("CFHR4", C["protect"])]:
        gi = np.where(genes == gname)[0]
        if len(gi):
            ax.annotate(gname, (beta[gi[0]], lp[gi[0]]), xytext=(8, 8),
                        textcoords="offset points", fontsize=8, fontweight="bold",
                        color=color, arrowprops=dict(arrowstyle="->", color=color, lw=0.7, alpha=0.7))
    # reference lines: vertical at 0, horizontal Bonferroni (red) + nominal (blue)
    ax.axvline(0, color=C["ink"], lw=0.8, ls="--", alpha=0.5, zorder=1)
    ax.axhline(BONF, color=C["risk"], lw=1.0, ls="--", alpha=0.8, zorder=1)
    ax.axhline(-np.log10(0.05), color=C["protect"], lw=0.8, ls="--", alpha=0.6, zorder=1)
    ax.text(0.99, BONF + 0.04, "Bonferroni", fontsize=6.5, color=C["risk"], va="bottom", ha="right",
            transform=ax.get_yaxis_transform())
    ax.text(0.99, -np.log10(0.05) + 0.04, "P < 0.05", fontsize=6.5, color=C["protect"], va="bottom", ha="right",
            transform=ax.get_yaxis_transform())
    ax.grid(axis="y", color=C["grid"], lw=0.5, alpha=0.6, zorder=0)
    # symmetric x-axis
    xmax = max(abs(beta.min()), abs(beta.max())) * 1.1
    ax.set_xlim(-xmax, xmax)
    ax.set_xlabel("log odds ratio (pQTL → CRC)")
    ax.set_ylabel(r"$-\log_{10}(P)$")
    ax.set_title("Proteome-wide MR (168 immune genes)")
    ax.legend(handles=[Patch(color=C["risk"], label="Risk (log OR > 0)"),
                       Patch(color=C["protect"], label="Protective (log OR < 0)"),
                       Patch(facecolor="none", edgecolor=C["ink"], label="FDR < 0.05 (diamond)")],
              frameon=False, fontsize=7, loc="upper left")
    panel_label(ax, "a")
    fig.tight_layout()
    save(fig, "FigS4_volcano")

# ---------- Fig S5: Manhattan (alternating chromosome colors) ----------
def fig_s5_manhattan():
    genes, beta, p, fdr = load_mr()
    pos = {}
    with open(f"{DATA}/immune_cis_pqtl_instruments.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pos[r["gene"]] = (int(float(r["CHR"])), int(float(r["BP"])))
    chrs, bps = [], []
    for g in genes:
        if g in pos:
            chrs.append(pos[g][0]); bps.append(pos[g][1])
        else:
            chrs.append(0); bps.append(0)
    chrs = np.array(chrs); bps = np.array(bps)
    lp = -np.log10(p)
    # cumulative position: fixed-width chromosome blocks (avoids tick-label overlap)
    chr_sorted = sorted(c for c in set(chrs) if c > 0)
    cum = np.zeros_like(bps, dtype=float)
    ticks, tick_lab = [], []
    offset = 0.0
    for c in chr_sorted:
        m = chrs == c
        span = bps[m].max() - bps[m].min()
        if span > 0:
            cum[m] = (bps[m] - bps[m].min()) / span * 0.9 + offset + 0.05
        else:
            cum[m] = offset + 0.5
        ticks.append(offset + 0.5)
        tick_lab.append(str(c))
        offset += 1.0
    fig, ax = plt.subplots(figsize=(7.6, 3.2))
    # alternating colors per chromosome (qqman style: dark/light blue)
    c_alt = [C["protect"] if i % 2 == 0 else "#8FBFE0" for i in range(len(set(chrs)))]
    for i, c in enumerate(sorted(set(chrs))):
        if c == 0:
            continue
        m = chrs == c
        ax.scatter(cum[m], lp[m], s=14, c=c_alt[i], alpha=0.6, edgecolors="none", zorder=1)
    # SERPING1 highlight: red diamond (qqman convention)
    si = np.where(genes == "SERPING1")[0]
    if len(si):
        ax.scatter([cum[si[0]]], [lp[si[0]]], s=150, marker="D", c=C["risk"],
                   edgecolors=C["ink"], linewidths=1.2, zorder=4)
        ax.annotate("SERPING1", (cum[si[0]], lp[si[0]]), xytext=(8, 8), textcoords="offset points",
                    fontsize=10, fontweight="bold", color=C["risk"],
                    arrowprops=dict(arrowstyle="->", color=C["risk"], lw=0.9))
    # nominal complement genes (C8G, CFHR4): blue diamonds (above P<0.05, below Bonferroni)
    for gname in ("C8G", "CFHR4"):
        gi = np.where(genes == gname)[0]
        if len(gi):
            ax.scatter([cum[gi[0]]], [lp[gi[0]]], s=110, marker="D", c=C["protect"],
                       edgecolors=C["ink"], linewidths=0.9, zorder=3)
            ax.annotate(gname, (cum[gi[0]], lp[gi[0]]), xytext=(6, 6), textcoords="offset points",
                        fontsize=8, fontweight="bold", color=C["protect"],
                        arrowprops=dict(arrowstyle="->", color=C["protect"], lw=0.6, alpha=0.8))
    # two threshold lines: Bonferroni (red) + nominal P<0.05 (blue)
    ax.axhline(BONF, color=C["risk"], lw=1.0, ls="--", alpha=0.8, zorder=1)
    ax.axhline(-np.log10(0.05), color=C["protect"], lw=0.8, ls="--", alpha=0.6, zorder=1)
    ax.text(0.99, BONF + 0.04, "Bonferroni", fontsize=6.5, color=C["risk"], va="bottom", ha="right",
            transform=ax.get_yaxis_transform())
    ax.text(0.99, -np.log10(0.05) + 0.04, "P < 0.05", fontsize=6.5, color=C["protect"], va="bottom", ha="right",
            transform=ax.get_yaxis_transform())
    ax.set_xticks(ticks); ax.set_xticklabels(tick_lab, fontsize=8)
    ax.set_xlim(-0.4, offset + 0.4)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel(r"$-\log_{10}(P)$")
    ax.set_title("Manhattan plot: cis-pQTL → CRC (168 genes)")
    ax.grid(axis="y", color=C["grid"], lw=0.5, alpha=0.6, zorder=0)
    panel_label(ax, "b")
    fig.tight_layout()
    save(fig, "FigS5_manhattan")

if __name__ == "__main__":
    fig_s4_volcano()
    fig_s5_manhattan()
    print("DONE volcano + manhattan (styled)")
