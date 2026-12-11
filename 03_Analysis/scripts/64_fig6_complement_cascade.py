#!/usr/bin/env python3
"""Fig 6: complement cascade panorama.

(a) Expression Dz (MSI-H vs MSS) across 36 complement genes (TCGA COADREAD);
(b) cis-pQTL instrument strength (F) vs MR signal for 24 complement genes.

Data are traceable to:
  - panel a: autoresearch/experiments/h4-complement-msi/results/complement_msi.tsv
             (delta_z, p_mw produced by autoresearch/src/complement_msi.py)
  - panel b: 03_Analysis/data/immune_cis_pqtl_instruments_gene.tsv (F) and
             03_Analysis/data/mr_results.tsv (CRC pval)
Gene classification mirrors COMPLEMENT_CLASS in generate_tables.py.
"""
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style import C, panel_label, save

BASE = "03_Analysis/data"
RES = "autoresearch/experiments/h4-complement-msi/results/complement_msi.tsv"
OUT = "Fig6_complement_cascade"

# mirrors COMPLEMENT_CLASS in generate_tables.py (Activator/Inhibitor/Receptor)
COMPLEMENT_CLASS = {
    "C1QA": "Activator", "C1QB": "Activator", "C1QC": "Activator", "C1QBP": "Receptor",
    "C1R": "Activator", "C1S": "Activator", "C1RL": "Activator",
    "MBL2": "Activator", "FCN1": "Activator", "FCN2": "Activator", "FCN3": "Activator",
    "MASP1": "Activator", "MASP2": "Activator", "COLEC11": "Activator",
    "C2": "Activator", "C3": "Activator", "C4A": "Activator", "C4B": "Activator",
    "C5": "Activator", "C6": "Activator", "C7": "Activator",
    "C8A": "Activator", "C8B": "Activator", "C8G": "Activator", "C9": "Activator",
    "CFB": "Activator", "CFD": "Activator", "CFP": "Activator",
    "SERPING1": "Inhibitor",
    "CFH": "Inhibitor", "CFHR1": "Inhibitor", "CFHR2": "Inhibitor",
    "CFHR3": "Inhibitor", "CFHR4": "Inhibitor", "CFHR5": "Inhibitor",
    "CFI": "Inhibitor", "C4BPA": "Inhibitor", "C4BPB": "Inhibitor",
    "CD46": "Inhibitor", "CD55": "Inhibitor", "CD59": "Inhibitor",
    "CR1": "Inhibitor", "CR2": "Inhibitor", "VTN": "Inhibitor", "CLU": "Inhibitor",
    "C3AR1": "Receptor", "C5AR1": "Receptor", "C5AR2": "Receptor",
}

CC = {"Inhibitor": C["risk"], "Activator": C["protect"], "Receptor": C["neutral"]}

# ---- panel a: 36 complement genes, MSI-H vs MSS expression Dz ----
genes, dz, pv = [], [], []
with open(RES, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        genes.append(r["gene"])
        dz.append(float(r["delta_z"]))
        pv.append(float(r["p_mw"]))

order = np.argsort(dz)[::-1]  # highest Dz at the bottom (barh y=0)
genes = [genes[i] for i in order]
dz = [dz[i] for i in order]
pv = [pv[i] for i in order]

n_tot = len(genes)
n_up = sum(1 for d, p in zip(dz, pv) if p < 0.05 and d > 0)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 7.2))

y = np.arange(n_tot)
colors = [CC[COMPLEMENT_CLASS[g]] for g in genes]
ax1.barh(y, dz, color=colors, alpha=0.85)
ax1.set_yticks(y)
ax1.set_yticklabels(genes, fontsize=8)
ax1.axvline(0, color=C["ink"], lw=0.7)
ax1.set_xlabel("Expression Δz (MSI-H − MSS)", fontsize=9)
ax1.set_title("Complement cascade in MSI-H vs MSS (TCGA)", fontsize=8.5)
for yi, (d, p) in enumerate(zip(dz, pv)):
    if p < 0.05:
        ax1.text(d, yi, " *", va="center", fontsize=9)
ax1.text(0.02, 0.03, f"* P < 0.05 ({n_up}/{n_tot} genes up)",
         transform=ax1.transAxes, fontsize=8, color="gray", va="bottom", ha="left",
         bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85))
from matplotlib.patches import Patch
ax1.legend(handles=[Patch(color=CC[k], label=k) for k in ("Inhibitor", "Activator", "Receptor")],
           loc="upper right", fontsize=8, frameon=False)

# ---- panel b: F vs MR signal ----
fstat, mrp = {}, {}
with open(f"{BASE}/immune_cis_pqtl_instruments_gene.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        fstat[r["gene"]] = float(r["F"])
with open(f"{BASE}/mr_results.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["outcome"] == "CRC":
            mrp[r["gene"]] = float(r["pval"])

pts = [(g, fstat[g], mrp[g]) for g in sorted(COMPLEMENT_CLASS) if g in fstat and g in mrp]
for g, f, p in pts:
    hl = (g == "SERPING1")
    ax2.scatter(f, -np.log10(p), c=CC[COMPLEMENT_CLASS[g]], s=60, alpha=0.8,
                edgecolors="black" if hl else "white", linewidths=1.2 if hl else 0.5)
    if p < 0.05 or g == "SERPING1":
        ax2.annotate(g, (f, -np.log10(p)), fontsize=8, xytext=(4, 2),
                     textcoords="offset points", fontweight="bold" if hl else "normal")
ax2.axhline(-np.log10(0.05), color=C["neutral"], ls="--", lw=0.8)
ax2.set_xticks(np.arange(0, 2001, 500))
ax2.set_xlabel("cis-pQTL instrument strength (F)", fontsize=9)
ax2.set_ylabel("-log10(MR P)", fontsize=9)
ax2.set_title("MR signal concentrates at the gatekeeper", fontsize=8.5)
n_strong = sum(1 for g, f, p in pts if f > 100)
n_buffer = sum(1 for g, f, p in pts if f > 100 and p >= 0.05)
ax2.axvline(100, color=C["neutral"], ls=":", lw=0.8)
ax2.text(0.02, 0.97, f"{n_buffer} of {n_strong} genes with F>100\nshow no MR signal (buffered)",
         transform=ax2.transAxes, fontsize=8, color="gray", va="top", ha="left")
print(f"panel a: {n_up}/{n_tot} genes up (MSI-H enrichment, P<0.05)")
print(f"panel b: {len(pts)} cascade genes plotted; F>100 = {n_strong}; buffered (F>100 & P>=0.05) = {n_buffer}")

panel_label(ax1, "a")
panel_label(ax2, "b")
plt.tight_layout()
save(fig, OUT)
