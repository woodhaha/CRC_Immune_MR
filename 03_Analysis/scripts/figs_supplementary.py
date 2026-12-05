#!/usr/bin/env python3
"""Generate supplementary figures: FigS1 locuszoom, FigS2 multi-IV sensitivity, FigS3 four-pathway hub."""
import csv, os, sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

DATA = "03_Analysis/data"

# =====================================================================
# Fig S1 — SERPING1 regional association (locuszoom, 2 panels)
# =====================================================================
def fig_s1_locuszoom():
    pos, pp, pc = [], [], []
    with open(f"{DATA}/coloc_serping1.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pos.append(int(float(r["POS"]))); pp.append(float(r["p_pqtl"])); pc.append(float(r["p_crc"]))
    pos = np.array(pos) / 1e6  # Mb
    pp, pc = np.array(pp), np.array(pc)
    lp, lc = -np.log10(pp), -np.log10(pc)
    lead = int(np.argmin(pp))

    from matplotlib.lines import Line2D
    fig, ax = plt.subplots(figsize=(5.4, 3.8))
    # pQTL signal (left axis, red)
    ax.scatter(pos, lp, s=16, c=C["risk"], alpha=0.55, edgecolors="none", zorder=2)
    ax.scatter([pos[lead]], [lp[lead]], s=80, c=C["risk"], edgecolors=C["ink"], linewidths=0.8, zorder=4)
    ax.set_xlabel("Chromosome 11 position (Mb)")
    ax.set_ylabel(r"$-\log_{10}(P)$  pQTL (CKB)", color=C["risk"])
    ax.tick_params(axis="y", labelcolor=C["risk"])
    ax.grid(axis="y", color=C["grid"], lw=0.5, alpha=0.5, zorder=0)
    # CRC GWAS signal (right axis, blue)
    ax2 = ax.twinx()
    ax2.scatter(pos, lc, s=16, c=C["protect"], alpha=0.55, edgecolors="none", zorder=2)
    ax2.scatter([pos[lead]], [lc[lead]], s=80, c=C["protect"], edgecolors=C["ink"], linewidths=0.8, zorder=4)
    ax2.set_ylabel(r"$-\log_{10}(P)$  CRC GWAS (BBJ)", color=C["protect"])
    ax2.tick_params(axis="y", labelcolor=C["protect"])
    # title with colocalization result
    ax.set_title("SERPING1 colocalization (PP.H4 = 86.4%)", fontsize=9)
    # combined legend
    ax.legend(handles=[Line2D([0], [0], marker="o", linestyle="none", color=C["risk"], label="pQTL (CKB)"),
                       Line2D([0], [0], marker="o", linestyle="none", color=C["protect"], label="CRC GWAS (BBJ)")],
              frameon=False, fontsize=7, loc="upper right")
    fig.tight_layout()
    save(fig, "FigS1_SERPING1_locuszoom")

# =====================================================================
# Fig S2 — multi-instrument sensitivity (forest + leave-one-out)
# =====================================================================
def fig_s2_multiv():
    # estimates: (label, OR, lo, hi, kind)
    rows = [
        ("IV1  chr11:57.6 Mb (F=1295)", 1.101, 1.048, 1.157, "lead"),
        ("IV2  chr11:58.2 Mb (F=255)",   1.101, 0.968, 1.251, "iv"),
        ("IV3  chr11:58.8 Mb (F=69)",    1.033, 0.823, 1.296, "iv"),
        ("IVW (3 instruments)",          1.098, 1.052, 1.146, "pooled"),
        ("Weighted median",              1.101, np.nan, np.nan, "pooled"),
    ]
    loo = [
        ("Drop IV1", 1.092, 1.003, 1.188),
        ("Drop IV2", 1.098, 1.046, 1.152),
        ("Drop IV3", 1.101, 1.054, 1.150),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={"width_ratios": [1.15, 1]})

    # (a) forest
    ax = axes[0]
    y = np.arange(len(rows))[::-1]
    for i, (label, or_, lo, hi, kind) in enumerate(rows):
        color = C["risk"] if kind == "lead" else (C["hl"] if kind == "pooled" else C["neutral"])
        ax.errorbar(or_, y[i], xerr=[[or_ - lo], [hi - or_]] if not np.isnan(lo) else None,
                    fmt="o" if not np.isnan(lo) else "D", color=color, ecolor=color,
                    elinewidth=1.1, ms=5, capsize=3, zorder=3)
    ax.axvline(1.0, color=C["ink"], lw=0.8, ls="--", zorder=2)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(0.7, 1.6)
    ax.set_xticks([0.8, 1.0, 1.25, 1.5])
    ax.set_xticklabels(["0.8", "1.0", "1.25", "1.5"])
    ax.set_xlabel("Odds ratio (log scale)")
    ax.set_title("Multi-instrument MR", fontsize=8)
    panel_label(ax, "a")

    # (b) leave-one-out
    ax = axes[1]
    y2 = np.arange(len(loo))[::-1]
    for i, (label, or_, lo, hi) in enumerate(loo):
        ax.errorbar(or_, y2[i], xerr=[[or_ - lo], [hi - or_]], fmt="o", color=C["protect"],
                    ecolor=C["protect"], elinewidth=1.1, ms=5, capsize=3, zorder=3)
    ax.axvline(1.0, color=C["ink"], lw=0.8, ls="--", zorder=2)
    ax.axvline(1.098, color=C["risk"], lw=0.8, ls=":", zorder=2)
    ax.set_yticks(y2); ax.set_yticklabels([r[0] for r in loo], fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(0.9, 1.35)
    ax.set_xticks([0.9, 1.0, 1.1, 1.2, 1.3])
    ax.set_xticklabels(["0.9", "1.0", "1.1", "1.2", "1.3"])
    ax.set_xlabel("IVW OR after dropping one instrument")
    ax.set_title("Leave-one-out", fontsize=8)
    ax.text(0.03, 0.05, "dotted = full IVW (1.098)", transform=ax.transAxes, fontsize=6.5, color=C["ink"])
    panel_label(ax, "b")
    fig.tight_layout()
    save(fig, "FigS2_multiv_sensitivity")

# =====================================================================
# Fig S3 — four-pathway hub schematic
# =====================================================================
def fig_s3_hub():
    fig, ax = plt.subplots(figsize=(6.8, 3.6))
    ax.axis("off")
    # center hub
    ax.add_patch(plt.Rectangle((0.36, 0.42), 0.28, 0.16, color=C["hl"], ec=C["ink"], lw=0.8))
    ax.text(0.5, 0.50, "SERPING1\n(C1-INH)", ha="center", va="center", fontsize=8.5, fontweight="bold", color="white")
    ax.text(0.5, 0.36, "multi-pathway hub", ha="center", va="center", fontsize=6.5, color=C["ink"], style="italic")
    # four branches
    branches = [
        ("Complement",        "C1R, C1S, C3, C5",       (0.06, 0.62), 0.20),
        ("Coagulation",       "F11",                     (0.72, 0.62), 0.20),
        ("Kallikrein-kinin",  "KLKB1",                   (0.06, 0.10), 0.20),
        ("Fibrinolysis",      "PLG, CPB2",               (0.72, 0.10), 0.20),
    ]
    for name, genes, (x, y), w in branches:
        ax.add_patch(plt.Rectangle((x, y), w, 0.14, color="#F5F5F5", ec=C["ink"], lw=0.7))
        ax.text(x + w/2, y + 0.085, name, ha="center", va="center", fontsize=7.5, fontweight="bold", color=C["ink"])
        ax.text(x + w/2, y + 0.035, genes, ha="center", va="center", fontsize=6.5, color="#666666")
    # arrows from hub to branches
    for (x, y) in [(0.36, 0.54), (0.64, 0.54), (0.36, 0.46), (0.64, 0.46)]:
        ax.annotate("", xy=(x + (0.12 if x < 0.5 else -0.12), y + (0.06 if y > 0.5 else -0.06)),
                    xytext=(x, y), arrowprops=dict(arrowstyle="->", color=C["ink"], lw=0.8))
    ax.text(0.5, 0.96, "SERPING1 as a hub of four plasma proteolytic cascades", ha="center", fontsize=9, fontweight="bold", color=C["ink"])
    ax.text(0.5, 0.02, "Single-pathway hubs (F11, KLKB1, PLG, CPB2) show no MR signal; SERPING1 (multi-pathway hub) is causal",
            ha="center", fontsize=6.5, color="#666666", style="italic")
    save(fig, "FigS3_fourpathway_hub")

if __name__ == "__main__":
    fig_s1_locuszoom()
    fig_s2_multiv()
    fig_s3_hub()
    print("ALL SUPPLEMENTARY FIGURES DONE")
