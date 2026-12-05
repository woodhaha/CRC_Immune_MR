#!/usr/bin/env python3
"""Fig 9: CellOracle GRN inference + in-silico KO for SERPING1.

(a) Top TF -> SERPING1 regulatory edges (signed coefficient, ranked by |coef|).
(b) Predicted SERPING1 delta_X after STAT1 knockout, per cell type.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd
import h5py
import matplotlib.pyplot as plt
from plot_style import C, panel_label, save

DATA = "03_Analysis/data"
UPSTREAM = os.path.join(DATA, "serping1_upstream_tfs.tsv")
DELTA_STAT1 = os.path.join(DATA, "serping1_delta_ko_STAT1.tsv")
H5AD = os.path.join(DATA, "gse178341_celloracle.h5ad")

# ---------- panel (a): top upstream TFs ----------
up = pd.read_csv(UPSTREAM, sep="\t")
# one bar per TF: the single strongest edge (max |coef|)
top = up.loc[up.groupby("source")["coef_abs"].idxmax()].copy()
top = top.sort_values("coef_abs", ascending=False).head(12)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4),
                         gridspec_kw={"width_ratios": [1.05, 1]})

ax = axes[0]
colors = [C["hl"] if s in ("STAT1", "STAT3") else C["neutral"]
          for s in top["source"]]
y = np.arange(len(top))[::-1]
ax.barh(y, top["coef_mean"].values, color=colors, height=0.62)
ax.axvline(0, color=C["ink"], lw=0.6)
ax.set_yticks(y)
ax.set_yticklabels([f"{s}  ({c})" for s, c in zip(top["source"], top["cluster"])],
                   fontsize=7.5)
ax.set_xlabel("TF → SERPING1 coefficient")
ax.set_xlim(-0.19, 0.19)
ax.set_title("Top upstream regulators", fontsize=8)
# legend for highlight
import matplotlib.patches as mpatches
ax.legend(handles=[mpatches.Patch(color=C["hl"], label="STAT1 / STAT3"),
                   mpatches.Patch(color=C["neutral"], label="other TF")],
          frameon=False, loc="lower right", fontsize=7)
panel_label(ax, "a")

# ---------- panel (b): STAT1 KO -> SERPING1 delta per cell type ----------
d = pd.read_csv(DELTA_STAT1, sep="\t", index_col=0).iloc[:, 0]
d.name = "delta"
f = h5py.File(H5AD, "r")
idx = [x.decode() if isinstance(x, bytes) else x for x in f["obs/_index"][:]]
codes = f["obs/clMidwayPr/codes"][:]
cats = [x.decode() if isinstance(x, bytes) else x for x in f["obs/clMidwayPr/categories"][:]]
f.close()
cell2cluster = dict(zip(idx, [cats[int(c)] for c in codes]))

df = pd.DataFrame({"delta": d})
df["cluster"] = [cell2cluster.get(c, "Unknown") for c in df.index]
means = df.groupby("cluster")["delta"].mean().sort_values()

ax = axes[1]
colors = [C["hl"] if cl == "Macro" else C["neutral"] for cl in means.index]
ax.barh(np.arange(len(means)), means.values, color=colors, height=0.62)
ax.axvline(0, color=C["ink"], lw=0.6)
ax.set_yticks(np.arange(len(means)))
ax.set_yticklabels(means.index, fontsize=7.5)
ax.set_xlabel("Δ SERPING1 (STAT1 KO)")
ax.set_xlim(-0.34, 0.02)
ax.set_title("In-silico STAT1 knockout", fontsize=8)
ax.legend(handles=[mpatches.Patch(color=C["hl"], label="Macrophage"),
                   mpatches.Patch(color=C["neutral"], label="other")],
          frameon=False, loc="upper right", bbox_to_anchor=(0.97, 1.0), fontsize=7)
panel_label(ax, "b")

fig.tight_layout()
save(fig, "Fig6_celloracle_STAT1")
