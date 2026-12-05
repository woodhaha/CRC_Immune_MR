#!/usr/bin/env python3
"""GRNBoost2 validation figure (cell-type-agnostic GRN).

(a) Top-15 TF -> SERPING1 importance. Mesenchymal/stromal TFs teal,
    STAT/IFN-axis TFs orange (STAT1 annotated with its rank).
(b) STAT1 importance across SERPING1 + ISG positive controls (GBP1, CXCL10)
    + complement non-ISG controls (C1S, C3), each annotated with rank/1823.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from plot_style import C, panel_label, save

DATA = "03_Analysis/data/grnboost2_serping1_adj.tsv"
df = pd.read_csv(DATA, sep="\t")

# ---- regulatory category classification ------------------------------------
IFN_STAT = {"STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6",
            "IRF1", "IRF2", "IRF3", "IRF4", "IRF5", "IRF6", "IRF7", "IRF8", "IRF9"}
MESENCHYMAL = {"SNAI1", "SNAI2", "SNAI3", "TWIST1", "TWIST2", "TCF21",
               "PRRX1", "PRRX2", "ZEB1", "ZEB2", "FOXC1", "FOXC2", "SOX9", "SOX10"}
MES_COLOR, IFN_COLOR = "#35978F", C["hl"]

N_TOP = 15
serp = df[df.target == "SERPING1"].sort_values("importance", ascending=False).head(N_TOP).copy()
serp = serp.iloc[::-1]  # for barh top-down = highest at top
cat = np.where(serp.TF.isin(IFN_STAT), IFN_COLOR,
               np.where(serp.TF.isin(MESENCHYMAL), MES_COLOR, C["neutral"]))

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6),
                         gridspec_kw={"width_ratios": [1.15, 1]})

# ---------- panel (a): top TF -> SERPING1 ----------
ax = axes[0]
y = np.arange(len(serp))
ax.barh(y, serp["importance"].values, color=cat, height=0.62)
ax.set_yticks(y)
ax.set_yticklabels(serp["TF"], fontsize=7.5)
ax.set_xlabel("Feature importance (TF → SERPING1)")
ax.set_title("GRNBoost2: top SERPING1 regulators", fontsize=8)
ax.set_xlim(0, serp["importance"].max() * 1.12)
# annotate STAT1 rank
r = N_TOP - np.where(serp.TF.values == "STAT1")[0][0]  # position in top-down view
ax.annotate("STAT1  rank 8/1,823", xy=(serp["importance"].values[np.where(serp.TF.values == "STAT1")[0][0]],
        y[np.where(serp.TF.values == "STAT1")[0][0]]),
        xytext=(0.6, 0.18), textcoords="axes fraction", fontsize=7,
        color=IFN_COLOR, arrowprops=dict(arrowstyle="-", color=IFN_COLOR, lw=0.7))
ax.legend(handles=[
    mpatches.Patch(color=MES_COLOR, label="Mesenchymal / stromal"),
    mpatches.Patch(color=IFN_COLOR, label="STAT / IFN axis"),
    mpatches.Patch(color=C["neutral"], label="Other")],
    frameon=False, loc="lower right", fontsize=7)
panel_label(ax, "a")

# ---------- panel (b): STAT1 importance across targets ----------
targets = ["C1S", "C3", "SERPING1", "CXCL10", "GBP1"]  # ascending STAT1 imp
isg = {"GBP1", "CXCL10"}
rows = []
for t in targets:
    sub = df[df.target == t]
    imp = sub.loc[sub.TF == "STAT1", "importance"].iloc[0]
    rank = (sub.sort_values("importance", ascending=False).TF.values == "STAT1").argmax() + 1
    rows.append((t, imp, rank))
rows = pd.DataFrame(rows, columns=["target", "imp", "rank"])

ax = axes[1]
colors = [IFN_COLOR if t == "SERPING1" else (MES_COLOR if t in isg else C["neutral"])
          for t in rows["target"]]
ax.barh(np.arange(len(rows)), rows["imp"].values, color=colors, height=0.6)
ax.set_yticks(np.arange(len(rows)))
ax.set_yticklabels(rows["target"], fontsize=7.5)
ax.set_xlabel("STAT1 feature importance")
ax.set_title("STAT1 is primary in ISGs, secondary in SERPING1", fontsize=8)
ax.set_xlim(0, rows["imp"].max() * 1.15)
for i, (t, imp, rank) in enumerate(zip(rows["target"], rows["imp"], rows["rank"])):
    ax.text(imp, i, f"  rank {rank}/1,823", va="center", fontsize=7, color=C["ink"])
ax.legend(handles=[
    mpatches.Patch(color=IFN_COLOR, label="SERPING1"),
    mpatches.Patch(color=MES_COLOR, label="ISG control (GBP1/CXCL10)"),
    mpatches.Patch(color=C["neutral"], label="Complement control (C1S/C3)")],
    frameon=False, loc="lower right", fontsize=7)
panel_label(ax, "b")

fig.tight_layout()
save(fig, "Fig9_grnboost2")
