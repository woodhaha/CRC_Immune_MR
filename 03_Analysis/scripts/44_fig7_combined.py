#!/usr/bin/env python3
"""Figure S6 (Fig 7 combined): SERPING1 transcriptional regulation.

Four distinct, data-rich visual idioms (replacing 4 plain horizontal bar charts):
  (a) CellOracle cell-type-specific TF -> SERPING1 signed regulatory dot-matrix
      (top 12 upstream TFs x 7 key lineages; color = signed coef_mean,
      size = -log10 P, dark ring = peak cluster).
  (b) CellOracle in-silico STAT1 vs STAT3 knockout single-cell IQR & paired
      mean dumbbell plot across the 6 responsive lineages (n = 2,932 cells).
  (c) GRNBoost2 cell-type-agnostic top 15 TF -> SERPING1 Cleveland lollipop
      with cumulative stromal vs IFN importance share micro-bar.
  (d) GRNBoost2 log-log rank-importance scree curves (1,823 TFs x 4 targets),
      pinpointing STAT1 as primary in ISGs (GBP1 #1, CXCL10 #3), secondary in
      SERPING1 (#8), and background noise in complement control C1S (#145).
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from plot_style import C, save

DATA = "03_Analysis/data"
INK = C["ink"]
MUTED = "#5A626E"
GRID = "#EAEFF4"
STRIPE = "#F7F9FC"
LEAD_BG = "#FFF7EB"

MES_COLOR = "#2A9D8F"
IFN_COLOR = C["hl"]
ST3_COLOR = C["protect"]

# =================== 1) Load CellOracle (a, b) ===================
up = pd.read_csv(os.path.join(DATA, "serping1_upstream_tfs.tsv"), sep="\t")
top = up.loc[up.groupby("source")["coef_abs"].idxmax()].copy()
top = top.sort_values("coef_abs", ascending=False).head(12).reset_index(drop=True)
top_tfs = top["source"].tolist()
peak_cluster = dict(zip(top["source"], top["cluster"]))
peak_coef = dict(zip(top["source"], top["coef_mean"]))

KEY_CLUSTERS = ["Macro", "Mono", "Endo", "Fibro", "Peri", "DC", "Epi"]
sub_up = up[up["source"].isin(top_tfs) & up["cluster"].isin(KEY_CLUSTERS)]
mat_coef = sub_up.pivot_table(index="source", columns="cluster", values="coef_mean", fill_value=0.0).reindex(index=top_tfs, columns=KEY_CLUSTERS, fill_value=0.0)
mat_nlp = sub_up.pivot_table(index="source", columns="cluster", values="-logp", fill_value=0.0).reindex(index=top_tfs, columns=KEY_CLUSTERS, fill_value=0.0)

# Single-cell KO distributions
with h5py.File(os.path.join(DATA, "gse178341_celloracle.h5ad"), "r") as hf:
    idx = [x.decode() if isinstance(x, bytes) else x for x in hf["obs/_index"][:]]
    codes = hf["obs/clMidwayPr/codes"][:]
    cats = [x.decode() if isinstance(x, bytes) else x for x in hf["obs/clMidwayPr/categories"][:]]
cell2cluster = dict(zip(idx, [cats[int(c)] for c in codes]))

s1 = pd.read_csv(os.path.join(DATA, "serping1_delta_ko_STAT1.tsv"), sep="\t", index_col=0).iloc[:, 0]
s3 = pd.read_csv(os.path.join(DATA, "serping1_delta_ko_STAT3.tsv"), sep="\t", index_col=0).iloc[:, 0]
ko_df = pd.DataFrame({"s1": s1, "s3": s3, "cluster": [cell2cluster.get(c, "Unknown") for c in s1.index]})

s1_means = ko_df.groupby("cluster")["s1"].mean()
# Same 6 responsive cell types (|STAT1 delta| >= 0.01), ordered with Macro at top
clusters = [c for c in s1_means.sort_values().index if abs(s1_means[c]) >= 0.01]  # most negative first

ko_stats = []
for c in clusters:
    sub = ko_df[ko_df["cluster"] == c]
    ko_stats.append({
        "cluster": c,
        "n": len(sub),
        "s1_mean": sub["s1"].mean(),
        "s1_q25": sub["s1"].quantile(0.25),
        "s1_q75": sub["s1"].quantile(0.75),
        "s1_pct_neg": 100.0 * (sub["s1"] < 0).mean(),
        "s3_mean": sub["s3"].mean(),
        "s3_q25": sub["s3"].quantile(0.25),
        "s3_q75": sub["s3"].quantile(0.75),
        "s3_pct_neg": 100.0 * (sub["s3"] < 0).mean(),
    })

# =================== 2) Load GRNBoost2 (c, d) ===================
gb = pd.read_csv(os.path.join(DATA, "grnboost2_serping1_adj.tsv"), sep="\t")
IFN_STAT = {"STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6",
            "IRF1", "IRF2", "IRF3", "IRF4", "IRF5", "IRF6", "IRF7", "IRF8", "IRF9"}
MESENCHYMAL = {"SNAI1", "SNAI2", "SNAI3", "TWIST1", "TWIST2", "TCF21",
               "PRRX1", "PRRX2", "ZEB1", "ZEB2", "FOXC1", "FOXC2", "SOX9", "SOX10",
               "WISP2"}

N_TOP = 15
serp = gb[gb.target == "SERPING1"].sort_values("importance", ascending=False).head(N_TOP).copy().reset_index(drop=True)
serp["axis"] = np.where(serp.TF.isin(IFN_STAT), "IFN",
                        np.where(serp.TF.isin(MESENCHYMAL), "Mes", "Other"))
tot_imp = serp["importance"].sum()
share_mes = 100.0 * serp.loc[serp["axis"] == "Mes", "importance"].sum() / tot_imp
share_ifn = 100.0 * serp.loc[serp["axis"] == "IFN", "importance"].sum() / tot_imp
share_oth = 100.0 - share_mes - share_ifn
print(f"[c] Top-15 importance shares: Mesenchymal={share_mes:.1f}%, IFN/STAT={share_ifn:.1f}%, Other={share_oth:.1f}%")

targets_d = ["GBP1", "CXCL10", "SERPING1", "C1S"]
curves_d = {}
stat1_pos = {}
for t in targets_d:
    sub = gb[gb.target == t].sort_values("importance", ascending=False).reset_index(drop=True)
    ranks = np.arange(1, len(sub) + 1)
    imps = sub["importance"].values
    curves_d[t] = (ranks, imps)
    r_idx = int(np.where(sub["TF"].values == "STAT1")[0][0])
    stat1_pos[t] = (r_idx + 1, float(imps[r_idx]))
    print(f"[d] {t}: STAT1 rank={r_idx + 1}/1,823, imp={imps[r_idx]:.5f}")

# ============================ Figure Layout ==================================
fig = plt.figure(figsize=(7.55, 7.35), facecolor="white")

ax_a = fig.add_axes([0.110, 0.585, 0.345, 0.342])
ax_cbar = fig.add_axes([0.110, 0.525, 0.175, 0.013])
ax_b = fig.add_axes([0.600, 0.585, 0.375, 0.342])
ax_c = fig.add_axes([0.110, 0.068, 0.375, 0.352])
ax_c_bar = fig.add_axes([0.275, 0.123, 0.195, 0.029])
ax_d = fig.add_axes([0.600, 0.068, 0.375, 0.352])

# Exact left-rail aligned panel labels
fig.text(0.012, 0.972, "a", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.510, 0.972, "b", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.012, 0.456, "c", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.510, 0.456, "d", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)

# ==============================================================================
# Panel (a): CellOracle Signed TF x Cell-Type Dot-Matrix Heatmap
# ==============================================================================
norm_a = TwoSlopeNorm(vmin=-0.09, vcenter=0.0, vmax=0.14)
cmap_a = plt.cm.RdBu_r

ya = np.arange(len(top_tfs), dtype=float)[::-1]
for i, tf in enumerate(top_tfs):
    yi = ya[i]
    is_stat = tf in ("STAT1", "STAT3")
    if is_stat:
        ax_a.axhspan(yi - 0.47, yi + 0.47, color=LEAD_BG, lw=0, zorder=0)
    elif i % 2 == 0:
        ax_a.axhspan(yi - 0.47, yi + 0.47, color=STRIPE, lw=0, zorder=0)

    for j, cl in enumerate(KEY_CLUSTERS):
        cv = float(mat_coef.loc[tf, cl])
        nl = float(mat_nlp.loc[tf, cl])
        is_peak = (peak_cluster[tf] == cl)
        if abs(cv) < 0.002 and not is_peak:
            ax_a.scatter(j, yi, s=6, color="#D5DCE4", marker=".", zorder=2)
            continue
        sz = 18.0 + 4.4 * min(nl, 20.0)
        rgba = cmap_a(norm_a(cv))
        ax_a.scatter(j, yi, s=sz, facecolor=rgba,
                     edgecolor=INK if is_peak else "white",
                     linewidths=1.05 if is_peak else 0.45, zorder=4 if is_peak else 3)

    # Right-side peak coefficient annotation
    pc = peak_coef[tf]
    ax_a.text(len(KEY_CLUSTERS) - 0.28, yi, f"{pc:+.3f}",
              va="center", ha="left", fontsize=6.3,
              fontweight="bold" if is_stat else "normal",
              color=IFN_COLOR if is_stat else MUTED)

ax_a.set_xlim(-0.55, len(KEY_CLUSTERS) - 0.45)
ax_a.set_ylim(-0.6, len(top_tfs) - 0.4)
ax_a.set_xticks(range(len(KEY_CLUSTERS)))
ax_a.set_xticklabels(KEY_CLUSTERS, fontsize=6.9, rotation=28, ha="right", color=INK)
ax_a.set_yticks(ya)
ax_a.set_yticklabels(top_tfs, fontsize=7.0, color=INK)
ax_a.tick_params(axis="y", length=0, pad=3)
ax_a.tick_params(axis="x", length=2.0, pad=1.5)
for tick, tf in zip(ax_a.get_yticklabels(), top_tfs):
    if tf in ("STAT1", "STAT3"):
        tick.set_fontweight("bold")
        tick.set_color(IFN_COLOR)
ax_a.text(len(KEY_CLUSTERS) - 0.28, len(top_tfs) - 0.15, "Peak",
          fontsize=6.2, fontweight="bold", color=MUTED, va="bottom", ha="left")
ax_a.set_title("CellOracle: TF × lineage GRN edges", fontsize=8.4, loc="left", pad=10, color=INK)
ax_a.spines["left"].set_visible(False)
ax_a.spines["bottom"].set_visible(False)

# Compact colorbar + ring/size note below Panel a
sm = plt.cm.ScalarMappable(cmap=cmap_a, norm=norm_a)
sm.set_array([])
cb = fig.colorbar(sm, cax=ax_cbar, orientation="horizontal")
cb.set_ticks([-0.08, 0.0, 0.08, 0.14])
cb.set_ticklabels(["-0.08", "0", "+0.08", "+0.14"])
cb.ax.tick_params(labelsize=6.0, length=2.0, pad=1)
cb.outline.set_linewidth(0.5)
ax_cbar.set_xlabel(r"GRN coef (size $\propto -\log_{10} P$; ring = peak)",
                   fontsize=6.1, color=MUTED, labelpad=2)

# ==============================================================================
# Panel (b): CellOracle In-Silico STAT1 vs STAT3 KO — Single-Cell IQR Dumbbell
# ==============================================================================
yb = np.arange(len(ko_stats), dtype=float)[::-1]  # Macro at top

for i, st in enumerate(ko_stats):
    yi = yb[i]
    is_mac = (st["cluster"] == "Macro")
    if is_mac:
        ax_b.axhspan(yi - 0.45, yi + 0.45, color=LEAD_BG, lw=0, zorder=0)
        ax_b.axhline(yi - 0.45, color="#F0C98D", lw=0.55, zorder=1)
        ax_b.axhline(yi + 0.45, color="#F0C98D", lw=0.55, zorder=1)
    elif i % 2 == 0:
        ax_b.axhspan(yi - 0.45, yi + 0.45, color=STRIPE, lw=0, zorder=0)

    # Dumbbell connector between STAT1 and STAT3 means
    ax_b.plot([st["s1_mean"], st["s3_mean"]], [yi + 0.14, yi - 0.14],
              color="#7B8694", lw=1.0, alpha=0.65, zorder=2)

    # STAT1 KO: IQR range + mean diamond (amber)
    ax_b.plot([st["s1_q25"], st["s1_q75"]], [yi + 0.14, yi + 0.14],
              color=IFN_COLOR, lw=2.4, alpha=0.38, solid_capstyle="round", zorder=3)
    ax_b.scatter(st["s1_mean"], yi + 0.14, marker="D", s=44 if is_mac else 34,
                 facecolor=IFN_COLOR, edgecolor="white", linewidths=0.7, zorder=5)

    # STAT3 KO: IQR range + mean circle (steel-blue)
    ax_b.plot([st["s3_q25"], st["s3_q75"]], [yi - 0.14, yi - 0.14],
              color=ST3_COLOR, lw=2.4, alpha=0.38, solid_capstyle="round", zorder=3)
    ax_b.scatter(st["s3_mean"], yi - 0.14, marker="o", s=44 if is_mac else 34,
                 facecolor=ST3_COLOR, edgecolor="white", linewidths=0.7, zorder=5)

    # Compact numeric annotation on left of Macro or right of others
    if is_mac:
        ax_b.text(st["s1_q25"] - 0.014, yi + 0.14, f"{st['s1_mean']:.2f}",
                  va="center", ha="right", fontsize=6.4, fontweight="bold", color=IFN_COLOR)
        ax_b.text(st["s3_mean"] + 0.022, yi - 0.34, f"{st['s3_mean']:.2f}",
                  va="center", ha="left", fontsize=6.3, fontweight="bold", color=ST3_COLOR)
        ax_b.text(-0.37, yi - 0.34, "2.1× stronger STAT1 (91% ↓)",
                  va="center", ha="center", fontsize=6.0, color=INK, style="italic")

ax_b.axvline(0.0, color=INK, lw=0.8, ls="--", zorder=2)
ax_b.set_yticks(yb)
ax_b.set_yticklabels([f"{s['cluster']}\n(n={s['n']:,})" for s in ko_stats],
                     fontsize=6.9, color=INK, linespacing=1.08)
ax_b.tick_params(axis="y", length=0, pad=3)
for tick, st in zip(ax_b.get_yticklabels(), ko_stats):
    if st["cluster"] == "Macro":
        tick.set_fontweight("bold")
ax_b.set_xlim(-0.56, 0.055)
ax_b.set_ylim(-0.58, len(ko_stats) - 0.42)
ax_b.set_xticks([-0.5, -0.4, -0.3, -0.2, -0.1, 0.0])
ax_b.set_xticklabels(["-0.5", "-0.4", "-0.3", "-0.2", "-0.1", "0"], fontsize=7.2)
ax_b.set_xlabel(r"$\Delta$ SERPING1 after in-silico KO (mean + IQR)", fontsize=7.8, labelpad=3)
ax_b.set_title("CellOracle: STAT1 vs STAT3 KO (single-cell)", fontsize=8.4, loc="left", pad=10, color=INK)
ax_b.grid(axis="x", color=GRID, lw=0.55, zorder=0)
ax_b.set_axisbelow(True)

h_b = [
    Line2D([], [], color=IFN_COLOR, marker="D", ms=5.0, lw=2.0, label="STAT1 KO (mean + IQR)"),
    Line2D([], [], color=ST3_COLOR, marker="o", ms=5.2, lw=2.0, label="STAT3 KO (mean + IQR)"),
]
ax_b.legend(handles=h_b, loc="lower left", bbox_to_anchor=(0.015, 0.025),
            fontsize=6.4, frameon=True, facecolor="white", edgecolor="#DFE4EA",
            framealpha=0.95, handletextpad=0.35, borderpad=0.32)

# ==============================================================================
# Panel (c): GRNBoost2 Top 15 Regulators — Cleveland Lollipop + Share Micro-Bar
# ==============================================================================
yc = np.arange(N_TOP, dtype=float)[::-1]  # Rank 1 (SNAI2) at top
ax_col_map = {"Mes": MES_COLOR, "IFN": IFN_COLOR, "Other": "#9AA4B2"}

for i, row in serp.iterrows():
    yi = yc[i]
    tf, imp, ax_cat = row["TF"], float(row["importance"]), row["axis"]
    col = ax_col_map[ax_cat]
    is_stat1 = (tf == "STAT1")
    if is_stat1:
        ax_c.axhspan(yi - 0.46, yi + 0.46, color=LEAD_BG, lw=0, zorder=0)
        ax_c.axhline(yi - 0.46, color="#F0C98D", lw=0.55, zorder=1)
        ax_c.axhline(yi + 0.46, color="#F0C98D", lw=0.55, zorder=1)
    elif i % 2 == 0:
        ax_c.axhspan(yi - 0.46, yi + 0.46, color=STRIPE, lw=0, zorder=0)

    ax_c.plot([0.0, imp], [yi, yi], color=col, lw=1.9 if is_stat1 else 1.45, alpha=0.88, zorder=2)
    ax_c.scatter(imp, yi, s=46 if is_stat1 else 32, facecolor=col,
                 edgecolor=INK if is_stat1 else "white",
                 linewidths=0.95 if is_stat1 else 0.55, zorder=4)
    if is_stat1:
        ax_c.text(imp + 0.006, yi, f"{imp:.3f} (rank 8)", va="center", ha="left",
                  fontsize=6.7, fontweight="bold", color=IFN_COLOR, zorder=5)
    elif i < 4:
        ax_c.text(imp + 0.004, yi, f"{imp:.3f}", va="center", ha="left",
                  fontsize=6.2, color=MUTED, zorder=5)

ax_c.set_yticks(yc)
ax_c.set_yticklabels([f"{r['TF']}" for _, r in serp.iterrows()], fontsize=7.0, color=INK)
ax_c.tick_params(axis="y", length=0, pad=3)
for tick, tf in zip(ax_c.get_yticklabels(), serp["TF"]):
    if tf == "STAT1":
        tick.set_fontweight("bold")
        tick.set_color(IFN_COLOR)
ax_c.set_xlim(0.0, 0.186)
ax_c.set_ylim(-0.6, N_TOP - 0.4)
ax_c.set_xticks([0.0, 0.05, 0.10, 0.15])
ax_c.set_xticklabels(["0", "0.05", "0.10", "0.15"], fontsize=7.2)
ax_c.set_xlabel("Feature importance (TF → SERPING1)", fontsize=7.8, labelpad=3)
ax_c.set_title("GRNBoost2: stromal leaders outrank STAT1", fontsize=8.4, loc="left", pad=8, color=INK)
ax_c.grid(axis="x", color=GRID, lw=0.55, zorder=0)
ax_c.set_axisbelow(True)

# Legend positioned cleanly above the inset share bar (middle-right open area)
h_c = [
    Line2D([], [], color="none", marker="o", ms=5.2, mfc=MES_COLOR, mec="white", label="Mesenchymal / stromal"),
    Line2D([], [], color="none", marker="o", ms=5.2, mfc=IFN_COLOR, mec="white", label="STAT / IFN axis"),
    Line2D([], [], color="none", marker="o", ms=5.2, mfc="#9AA4B2", mec="white", label="Other TF"),
]
ax_c.legend(handles=h_c, loc="center right", bbox_to_anchor=(0.99, 0.43),
            fontsize=6.3, frameon=True, facecolor="white", edgecolor="#DFE4EA",
            framealpha=0.95, handletextpad=0.25, borderpad=0.30, labelspacing=0.22)

# Inset 100% stacked cumulative share micro-bar in lower-right open space of Panel c
ax_c_bar.barh(0, share_mes, height=0.62, color=MES_COLOR, edgecolor="white", lw=0.5)
ax_c_bar.barh(0, share_ifn, left=share_mes, height=0.62, color=IFN_COLOR, edgecolor="white", lw=0.5)
ax_c_bar.barh(0, share_oth, left=share_mes + share_ifn, height=0.62, color="#9AA4B2", edgecolor="white", lw=0.5)
ax_c_bar.text(share_mes / 2.0, 0, f"{share_mes:.0f}%", ha="center", va="center",
              fontsize=6.0, color="white", fontweight="bold")
ax_c_bar.text(share_mes + share_ifn / 2.0, 0, f"{share_ifn:.0f}%", ha="center", va="center",
              fontsize=5.5, color="white", fontweight="bold")
ax_c_bar.text(share_mes + share_ifn + share_oth / 2.0, 0, f"{share_oth:.0f}%", ha="center", va="center",
              fontsize=5.8, color="white", fontweight="bold")
ax_c_bar.set_xlim(0, 100)
ax_c_bar.set_ylim(-0.5, 0.5)
ax_c_bar.axis("off")
ax_c_bar.set_title("Top-15 importance share", fontsize=6.1, color=MUTED, fontweight="bold", pad=2, loc="left")

# ==============================================================================
# Panel (d): Log-Log Rank-Importance Scree Curves (1,823 TFs x 4 Targets)
# ==============================================================================
ax_d.axvspan(0.85, 5.5, color="#EEF8F6", lw=0, zorder=0)
ax_d.text(1.06, 0.0055, "Primary TF\nzone (top 5)", fontsize=6.0, color="#1F7A70",
          va="center", ha="left", style="italic", linespacing=1.18)

STYLE_D = {
    "GBP1":     ("#1C7C72", "-",  1.65, "GBP1 (ISG ctrl)"),
    "CXCL10":   ("#59B3A5", "--", 1.35, "CXCL10 (ISG ctrl)"),
    "SERPING1": (IFN_COLOR, "-",  2.05, "SERPING1"),
    "C1S":      ("#8A94A3", ":",  1.35, "C1S (compl. ctrl)"),
}

CALLOUT_D = {
    "GBP1":     (12, -2,  "left",  "GBP1\nSTAT1 #1 (0.272)"),
    "CXCL10":   (12, 8,   "left",  "CXCL10\nSTAT1 #3 (0.070)"),
    "SERPING1": (14, 15,  "left",  "SERPING1\nSTAT1 #8 (0.021)"),
    "C1S":      (-12, 18, "right", "C1S\nSTAT1 #145 (0.0002)"),
}

for t in targets_d:
    ranks, imps = curves_d[t]
    col, ls, lw, lbl = STYLE_D[t]
    mask = (ranks <= 350) & (imps > 5e-5)
    ax_d.plot(ranks[mask], imps[mask], color=col, ls=ls, lw=lw,
              alpha=0.95 if t == "SERPING1" else 0.85, label=lbl, zorder=3 if t != "SERPING1" else 4)

    sr, simp = stat1_pos[t]
    # Vertical guide drop line from STAT1 dot down to x-axis
    ax_d.plot([sr, sr], [8e-5, simp], color=col, lw=0.7, ls=":", alpha=0.65, zorder=2)
    ax_d.scatter(sr, simp, marker="D" if t == "SERPING1" else "o",
                 s=62 if t == "SERPING1" else 46,
                 facecolor=col, edgecolor=INK if t == "SERPING1" else "white",
                 linewidths=1.05 if t == "SERPING1" else 0.75, zorder=6)

    dx, dy, ha, txt = CALLOUT_D[t]
    ax_d.annotate(
        txt, (sr, simp), xytext=(dx, dy), textcoords="offset points",
        fontsize=6.4 if t == "SERPING1" else 6.1,
        fontweight="bold" if t == "SERPING1" else "normal",
        color=IFN_COLOR if t == "SERPING1" else col,
        ha=ha, va="center", linespacing=1.15,
        arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.7),
        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.80),
        zorder=7,
    )

ax_d.set_xscale("log")
ax_d.set_yscale("log")
ax_d.set_xlim(0.85, 360)
ax_d.set_ylim(8e-5, 0.52)
ax_d.set_xticks([1, 3, 10, 30, 100, 300])
ax_d.set_xticklabels(["1", "3", "10", "30", "100", "300"], fontsize=7.2)
ax_d.set_yticks([1e-4, 1e-3, 1e-2, 1e-1])
ax_d.set_yticklabels([r"$10^{-4}$", r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$"], fontsize=7.1)
ax_d.xaxis.set_minor_locator(plt.NullLocator())
ax_d.set_xlabel("TF importance rank (1 to 1,823, log scale)", fontsize=7.8, labelpad=3)
ax_d.set_ylabel("GRNBoost2 importance (log scale)", fontsize=7.8)
ax_d.set_title("GRNBoost2: STAT1 primary in ISGs only", fontsize=8.4, loc="left", pad=8, color=INK)
ax_d.grid(color=GRID, lw=0.5, zorder=0)
ax_d.set_axisbelow(True)
ax_d.legend(loc="lower left", bbox_to_anchor=(0.015, 0.02),
            fontsize=6.0, frameon=True, facecolor="white", edgecolor="#DFE4EA",
            framealpha=0.94, handlelength=1.6, borderpad=0.28, labelspacing=0.22)

save(fig, "Fig7_celloracle_grnboost2", target_width_mm=178.0)
