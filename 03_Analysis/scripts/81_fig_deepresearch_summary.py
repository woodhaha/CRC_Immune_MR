"""Deep-research summary figure: ancestry-matched expression-layer evidence.
Panel A: SERPING1->CRC Wald/IVW estimates across resources (forest, log-OR axis).
Panel B: coloc.abf PP.H4 with prior-sensitivity ladder (pQTL / JCTF2022 / JCTF2024).
All numbers from落盘 results (77_/78_/80_ + 06_coloc). Publication style.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

plt.rcParams.update({
    "font.family": "Arial", "font.size": 9, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "figure.dpi": 300, "savefig.dpi": 300, "pdf.fonttype": 42,
})
OUT = Path(__file__).resolve().parent.parent / "figures"
C = {"eas": "#E08214", "eur": "#4477AA", "meta": "#888888", "pqtl": "#CC6677",
     "default": "#4477AA", "mid": "#EECC33", "cons": "#CC6677"}

fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.85, 3.25), gridspec_kw={"width_ratios": [1.15, 1]})

# ---- Panel A: forest ----
rows = [
    ("pQTL (CKB, EAS)",        1.101, 1.047, 1.157, C["pqtl"], "protein"),
    ("eQTL (eQTLGen, EUR)",    1.430, 1.189, 1.721, C["eur"],  "expression"),
    ("eQTL (MAEEA, EAS meta)", 1.265, 1.110, 1.442, C["eas"],  "expression"),
    ("eQTL (CBEA, Chinese)",   1.216, 1.090, 1.356, C["eas"],  "expression"),
    ("Trans-ancestry meta",    1.016, 0.995, 1.037, C["meta"], "expression"),
]
y = np.arange(len(rows))[::-1]
axA.axvline(1.0, color="black", lw=0.8, ls="--", zorder=1)
for yi, (lab, or_, lo, hi, col, _) in zip(y, rows):
    axA.plot([lo, hi], [yi, yi], color=col, lw=1.6, zorder=2)
    axA.plot(or_, yi, "o", color=col, ms=5, zorder=3)
    axA.text(hi + 0.03, yi, f"{or_:.3f}", va="center", ha="left", fontsize=8, color=col)
axA.set_yticks(y); axA.set_yticklabels([r[0] for r in rows], fontsize=8.5)
axA.set_xscale("log"); axA.set_xlim(0.95, 2.05); axA.minorticks_off()
axA.set_xticks([1.0, 1.1, 1.25, 1.5, 1.8]); axA.set_xticklabels(["1.0", "1.1", "1.25", "1.5", "1.8"])
axA.set_xlabel("Odds ratio per SD (95% CI), log scale", fontsize=9)
axA.set_title("(a) SERPING1 $\\rightarrow$ CRC estimates", fontsize=10, fontweight="bold", loc="left")
axA.text(0.98, 0.02, "EAS ancestry-matched re-estimation\nof the EUR expression signal", transform=axA.transAxes,
         ha="right", va="bottom", fontsize=7, style="italic", color="#555555")

# ---- Panel B: coloc PP.H4 prior ladder ----
analyses = ["pQTL$\\times$BBJ\nEAS$\\times$EAS", "JCTF2022\nn=465", "JCTF2024\nn=1,019"]
priors = ["default\np12=1e-5", "p12=5e-6", "p12=1e-6"]
vals = np.array([[86.4, 76.0, 38.8], [15.3, np.nan, 1.8], [58.3, 41.1, 12.3]])
x = np.arange(len(analyses)); w = 0.26
for j, (pr, col) in enumerate(zip(priors, [C["default"], C["mid"], C["cons"]])):
    v = vals[:, j]; mask = ~np.isnan(v)
    axB.bar(x[mask] + (j - 1) * w, v[mask], w, label=pr, color=col, edgecolor="black", linewidth=0.4)
    for xi, vi in zip(x[mask], v[mask]):
        axB.text(xi + (j - 1) * w, vi + 1.5, f"{vi:.0f}", ha="center", fontsize=7)
axB.axhline(75, color="black", lw=0.8, ls=":", zorder=0)
axB.text(1.0, 77, "75% threshold", fontsize=6.5, ha="center", color="#555555")
axB.set_xticks(x); axB.set_xticklabels(analyses, fontsize=7.5)
axB.set_ylim(0, 100); axB.set_ylabel("coloc.abf PP.H4 (%)", fontsize=9)
axB.set_title("(b) Colocalization posterior", fontsize=10, fontweight="bold", loc="left")
axB.legend(fontsize=6.5, frameon=False, loc="upper right", handlelength=1.2)

fig.tight_layout(pad=1.2)
for ext in ["png", "pdf"]:
    fig.savefig(OUT / f"Fig_deepresearch_summary.{ext}", bbox_inches="tight", pad_inches=0.03)
print("saved", OUT / "Fig_deepresearch_summary.png")
