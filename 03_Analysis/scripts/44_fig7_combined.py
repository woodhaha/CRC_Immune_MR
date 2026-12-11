#!/usr/bin/env python3
"""Fig 7 (combined): SERPING1 transcriptional regulation.

(a) CellOracle: top upstream TF -> SERPING1 edges (cell-type-specific GRN).
(b) CellOracle: in-silico STAT1 vs STAT3 knockout -> SERPING1 delta per cell type.
(c) Gradient-boosted regression: cell-type-agnostic top TF -> SERPING1 importance.
(d) Gradient-boosted regression: STAT1 importance across SERPING1 + ISG / complement controls.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import h5py
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from plot_style import C, panel_label, save

DATA = "03_Analysis/data"

# =================== CellOracle (a, b) ===================
UPSTREAM = os.path.join(DATA, "serping1_upstream_tfs.tsv")
DELTA_STAT1 = os.path.join(DATA, "serping1_delta_ko_STAT1.tsv")
H5AD = os.path.join(DATA, "gse178341_celloracle.h5ad")

up = pd.read_csv(UPSTREAM, sep="\t")
top = up.loc[up.groupby("source")["coef_abs"].idxmax()].copy()
top = top.sort_values("coef_abs", ascending=False).head(12)

DELTA_STAT3 = os.path.join(DATA, "serping1_delta_ko_STAT3.tsv")

f = h5py.File(H5AD, "r")
idx = [x.decode() if isinstance(x, bytes) else x for x in f["obs/_index"][:]]
codes = f["obs/clMidwayPr/codes"][:]
cats = [x.decode() if isinstance(x, bytes) else x for x in f["obs/clMidwayPr/categories"][:]]
f.close()
cell2cluster = dict(zip(idx, [cats[int(c)] for c in codes]))

def ko_means(path):
    d = pd.read_csv(path, sep="\t", index_col=0).iloc[:, 0]
    ddf = pd.DataFrame({"delta": d})
    ddf["cluster"] = [cell2cluster.get(c, "Unknown") for c in ddf.index]
    return ddf.groupby("cluster")["delta"].mean()

stat1 = ko_means(DELTA_STAT1)
stat3 = ko_means(DELTA_STAT3)
# show cell types with a meaningful effect; the remaining 13 have |delta| < 0.01
clusters = [c for c in stat1.sort_values().index if abs(stat1[c]) >= 0.01]

# =================== Gradient-boosted regression (c, d) ===================
GB = os.path.join(DATA, "grnboost2_serping1_adj.tsv")
gb = pd.read_csv(GB, sep="\t")
IFN_STAT = {"STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6",
            "IRF1", "IRF2", "IRF3", "IRF4", "IRF5", "IRF6", "IRF7", "IRF8", "IRF9"}
MESENCHYMAL = {"SNAI1", "SNAI2", "SNAI3", "TWIST1", "TWIST2", "TCF21",
               "PRRX1", "PRRX2", "ZEB1", "ZEB2", "FOXC1", "FOXC2", "SOX9", "SOX10",
               "WISP2"}
MES_COLOR, IFN_COLOR = "#35978F", C["hl"]

N_TOP = 15
serp = gb[gb.target == "SERPING1"].sort_values("importance", ascending=False).head(N_TOP).copy()
serp = serp.iloc[::-1]
gcat = np.where(serp.TF.isin(IFN_STAT), IFN_COLOR,
                np.where(serp.TF.isin(MESENCHYMAL), MES_COLOR, C["neutral"]))

targets = ["C1S", "SERPING1", "CXCL10", "GBP1"]
isg = {"GBP1", "CXCL10"}
rows = []
for t in targets:
    sub = gb[gb.target == t]
    imp = sub.loc[sub.TF == "STAT1", "importance"].iloc[0]
    rank = (sub.sort_values("importance", ascending=False).TF.values == "STAT1").argmax() + 1
    rows.append((t, imp, rank))
rows = pd.DataFrame(rows, columns=["target", "imp", "rank"])

# =================== figure ===================
fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.6),
                         gridspec_kw={"height_ratios": [1, 1]})

# ---- (a) CellOracle top upstream TFs ----
ax = axes[0, 0]
colors = [C["hl"] if s in ("STAT1", "STAT3") else C["neutral"] for s in top["source"]]
y = np.arange(len(top))[::-1]
ax.barh(y, top["coef_mean"].values, color=colors, height=0.62)
ax.axvline(0, color=C["ink"], lw=0.6)
ax.set_yticks(y)
ax.set_yticklabels([f"{s}  ({c})" for s, c in zip(top["source"], top["cluster"])], fontsize=7.5)
ax.set_xlabel("TF → SERPING1 coefficient")
ax.set_xlim(-0.19, 0.19)
ax.set_title("CellOracle: top upstream regulators", fontsize=8.5)
ax.legend(handles=[mpatches.Patch(color=C["hl"], label="STAT1 / STAT3"),
                   mpatches.Patch(color=C["neutral"], label="other TF")],
          frameon=False, loc="lower right", fontsize=7)
panel_label(ax, "a")

# ---- (b) CellOracle STAT1 vs STAT3 KO ----
ax = axes[0, 1]
y = np.arange(len(clusters))
h = 0.36
ax.barh(y + h/2, [stat1.get(c, 0) for c in clusters], height=h, color=C["hl"], label="STAT1 KO")
ax.barh(y - h/2, [stat3.get(c, 0) for c in clusters], height=h, color="#4575B4", label="STAT3 KO")
ax.axvline(0, color=C["ink"], lw=0.6)
ax.set_yticks(y)
ax.set_yticklabels(clusters, fontsize=7.5)
ax.set_xlabel("Δ SERPING1 (in-silico KO)")
ax.set_xlim(-0.34, 0.02)
ax.set_title("CellOracle: STAT1 vs STAT3 KO (top 6 cell types)", fontsize=8.5)
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.02, 0.98), fontsize=7)
panel_label(ax, "b")

# ---- (c) Gradient-boosted top TF importance ----
ax = axes[1, 0]
y = np.arange(len(serp))
ax.barh(y, serp["importance"].values, color=gcat, height=0.62)
ax.set_yticks(y)
ax.set_yticklabels(serp["TF"], fontsize=7.5)
ax.set_xlabel("Feature importance (TF → SERPING1)")
ax.set_title("Gradient-boosted: top SERPING1 regulators", fontsize=8.5)
ax.set_xlim(0, serp["importance"].max() * 1.12)
sidx = np.where(serp.TF.values == "STAT1")[0][0]
ax.text(serp["importance"].values[sidx] + 0.004, y[sidx],
        "STAT1  (rank 8)", va="center", fontsize=7, color=IFN_COLOR)
ax.legend(handles=[
    mpatches.Patch(color=MES_COLOR, label="Mesenchymal / stromal"),
    mpatches.Patch(color=IFN_COLOR, label="STAT / IFN axis"),
    mpatches.Patch(color=C["neutral"], label="Other")],
    frameon=False, loc="lower right", fontsize=7)
panel_label(ax, "c")

# ---- (d) Gradient-boosted STAT1 across targets ----
ax = axes[1, 1]
colors = [IFN_COLOR if t == "SERPING1" else (MES_COLOR if t in isg else C["neutral"])
          for t in rows["target"]]
ax.barh(np.arange(len(rows)), rows["imp"].values, color=colors, height=0.6)
ax.set_yticks(np.arange(len(rows)))
ax.set_yticklabels(rows["target"], fontsize=7.5)
ax.set_xlabel("STAT1 feature importance")
ax.set_title("Gradient-boosted: STAT1 primary in ISGs only", fontsize=8.5)
ax.set_xlim(0, rows["imp"].max() * 1.15)
for i, (t, imp, rank) in enumerate(zip(rows["target"], rows["imp"], rows["rank"])):
    ax.text(imp, i, f"  rank {rank}/1,823", va="center", fontsize=7, color=C["ink"])
ax.legend(handles=[
    mpatches.Patch(color=IFN_COLOR, label="SERPING1"),
    mpatches.Patch(color=MES_COLOR, label="ISG control (GBP1/CXCL10)"),
    mpatches.Patch(color=C["neutral"], label="Complement control (C1S)")],
    frameon=False, loc="lower right", fontsize=7)
panel_label(ax, "d")

fig.tight_layout()
save(fig, "Fig7_celloracle_grnboost2")
