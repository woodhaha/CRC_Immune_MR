"""Deep-research summary figure: ancestry-matched expression-layer evidence.
Panel A: SERPING1->CRC Wald/IVW estimates across resources (forest, log-OR axis).
Panel B: coloc.abf PP.H4 with prior-sensitivity ladder (pQTL / JCTF2022 / JCTF2024).
All numbers from落盘 results (77_/78_/80_ + 06_coloc). Publication style.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import csv
import math
from pathlib import Path

plt.rcParams.update({
    "font.family": "Arial", "font.size": 9, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "figure.dpi": 300, "savefig.dpi": 300, "pdf.fonttype": 42,
})
OUT = Path(__file__).resolve().parent.parent / "figures"
DATA = Path(__file__).resolve().parent.parent / "data"
C = {"eas": "#E08214", "eur": "#4477AA", "meta": "#888888", "pqtl": "#CC6677",
     "default": "#4477AA", "mid": "#EECC33", "cons": "#CC6677"}


def _wald_ci(beta_mr, se_mr):
    return math.exp(beta_mr), math.exp(beta_mr - 1.96 * se_mr), math.exp(beta_mr + 1.96 * se_mr)


def load_forest():
    """Forest numbers read from disk (asserted against manuscript), not hand-typed."""
    # pQTL Wald ratio at rs34052104 (coloc_serping1.tsv, POS 57384519)
    lead = next(r for r in csv.DictReader(open(DATA / "coloc_serping1.tsv", encoding="utf-8"), delimiter="\t")
                if r["POS"] == "57384519")
    bo, so = float(lead["beta_crc"]), float(lead["se_crc"])
    be, se = float(lead["beta_pqtl"]), float(lead["se_pqtl"])
    lr = bo / be
    se_lr = abs(lr) * math.sqrt((so / bo) ** 2 + (se / be) ** 2)
    pqtl = _wald_ci(lr, se_lr)
    # EUR eQTL (eqtl_mr_results.tsv, SERPING1 x CRC)
    eur = next(r for r in csv.DictReader(open(DATA / "eqtl_mr_results.tsv", encoding="utf-8"), delimiter="\t")
               if r["gene"] == "SERPING1" and r["outcome"] == "CRC")
    eur = _wald_ci(float(eur["beta_mr"]), float(eur["se_mr"]))
    # MAEEA / CBEA (eas_eqtl_ancestry_matched_mr.tsv, lead rs34052104)
    def wald_row(cohort):
        r = next(x for x in csv.DictReader(open(DATA / "eas_eqtl_ancestry_matched_mr.tsv", encoding="utf-8"), delimiter="\t")
                 if x["cohort"] == cohort and x["variant"] == "rs34052104")
        return float(r["OR"]), float(r["lo"]), float(r["hi"])
    maeea = wald_row("MAEEA")
    cbea = wald_row("CBEA")
    # trans-ancestry meta (serping1_transancestry_sensitivity.tsv, 4-IV IVW matching 49_ / manuscript)
    ta_rows = list(csv.DictReader(open(DATA / "serping1_transancestry_sensitivity.tsv", encoding="utf-8"), delimiter="\t"))
    ta_w = []
    for r in ta_rows:
        wr = float(r["beta_meta"]) / float(r["beta_exp"])
        se_wr = float(r["se_meta"]) / abs(float(r["beta_exp"]))
        ta_w.append((wr, 1.0 / se_wr ** 2))
    W_ta = sum(w for _, w in ta_w)
    b_ta = sum(wr * w for wr, w in ta_w) / W_ta
    se_ta = math.sqrt(1.0 / W_ta)
    meta = _wald_ci(b_ta, se_ta)

    rows = [
        ("pQTL (CKB, EAS)",        *pqtl, C["pqtl"], "protein"),
        ("eQTL (eQTLGen, EUR)",    *eur,  C["eur"],  "expression"),
        ("eQTL (MAEEA, EAS meta)", *maeea, C["eas"],  "expression"),
        ("eQTL (CBEA, Chinese)",   *cbea,  C["eas"],  "expression"),
        ("Trans-ancestry meta",    *meta,  C["meta"], "expression"),
    ]
    for (or_, ref) in [(pqtl[0], 1.101), (eur[0], 1.430), (maeea[0], 1.265), (cbea[0], 1.216), (meta[0], 1.016)]:
        assert abs(or_ - ref) < 0.001, f"forest OR drift: {or_} vs manuscript {ref}"
    print("forest loaded from disk (5 rows, asserted)")
    return rows


def load_coloc_vals():
    """PP.H4 ladder. Default pQTLxBBJ from coloc_summary.tsv; the prior-sensitivity
    (p12=5e-6 / 1e-6) and JCTF runs are printed to console only by 06_coloc.R / 78_ / 80_
    (radian has no non-interactive re-run), so those 8 cells stay as audited constants."""
    _c = {r["field"]: float(r["value"]) for r in csv.DictReader(open(DATA / "coloc_summary.tsv", encoding="utf-8"), delimiter="\t")}
    pp_h4 = _c["PP.H4.abf"]
    assert abs(pp_h4 - 0.864) < 0.01, f"PP.H4={pp_h4} off 86.4%"
    return np.array([[pp_h4 * 100, 76.0, 38.8], [15.3, np.nan, 1.8], [58.3, 41.1, 12.3]])


fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.85, 3.25), gridspec_kw={"width_ratios": [1.15, 1]})

# ---- Panel A: forest ----
rows = load_forest()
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
vals = load_coloc_vals()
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
