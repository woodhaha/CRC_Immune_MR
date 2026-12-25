"""Deep-research summary figure: ancestry-matched expression-layer evidence.
Panel A: SERPING1->CRC Wald/IVW estimates across resources (forest, log-OR axis).
Panel B: coloc.abf PP.H4 with prior-sensitivity ladder (pQTL / JCTF2022 / JCTF2024).
All numbers from落盘 results (77_/78_/80_ + 06_coloc). Publication style.
"""
import csv
import math
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import panel_label, save

OUT = Path(__file__).resolve().parent.parent / "figures"
DATA = Path(__file__).resolve().parent.parent / "data"
C = {"eas": "#E08214", "eur": "#4575B4", "meta": "#8C8C8C", "pqtl": "#D73027",
     "default": "#4575B4", "mid": "#E0A82E", "cons": "#D73027"}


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


fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.0, 3.4), gridspec_kw={"width_ratios": [1.18, 1.0]})

# ---- Panel A: forest ----
rows = load_forest()
y = np.arange(len(rows))[::-1]
axA.axvline(1.0, color="#8C8C8C", lw=0.9, ls="--", zorder=1)
for idx, (yi, (lab, or_, lo, hi, col, _)) in enumerate(zip(y, rows)):
    if idx % 2 == 0:
        axA.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
    axA.plot([lo, hi], [yi, yi], color=col, lw=1.65, zorder=2)
    axA.plot(or_, yi, "o", color=col, ms=5.8, mec="white", mew=0.6, zorder=3)
    axA.text(hi * 1.022, yi, f"{or_:.3f}", va="center", ha="left", fontsize=7.6,
             fontweight="bold", color=col)
axA.set_yticks(y); axA.set_yticklabels([r[0] for r in rows], fontsize=7.8)
axA.tick_params(axis="y", length=0)
axA.set_xscale("log"); axA.set_xlim(0.95, 2.18)
axA.xaxis.set_minor_locator(plt.NullLocator())
axA.xaxis.set_minor_formatter(plt.NullFormatter())
axA.set_xticks([1.0, 1.1, 1.25, 1.5, 1.8])
axA.set_xticklabels(["1.0", "1.1", "1.25", "1.5", "1.8"], fontsize=7.6)
axA.set_ylim(-0.68, len(rows) - 0.38)
axA.grid(axis="x", color="#ECECEC", lw=0.5, zorder=0); axA.set_axisbelow(True)
axA.set_xlabel("Odds ratio per SD (95% CI), log scale", fontsize=8.2)
axA.set_title(r"SERPING1 $\rightarrow$ CRC estimates", fontsize=8.6, pad=9)
axA.text(0.98, 0.04, "EAS ancestry-matched re-estimation\nof the EUR expression signal",
         transform=axA.transAxes, ha="right", va="bottom", fontsize=6.6, style="italic",
         color="#4A4A4A",
         bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#E2E5EA", alpha=0.92))
panel_label(axA, "a", x=-0.42, y=1.13)

# ---- Panel B: coloc PP.H4 prior ladder ----
analyses = [r"pQTL$\times$BBJ" + "\n" + r"EAS$\times$EAS", "JCTF2022\nn = 465", "JCTF2024\nn = 1,019"]
priors = [r"default ($p_{12}=10^{-5}$)", r"$p_{12}=5\times10^{-6}$", r"$p_{12}=10^{-6}$"]
vals = load_coloc_vals()
x = np.arange(len(analyses)); w = 0.26
for j, (pr, col) in enumerate(zip(priors, [C["default"], C["mid"], C["cons"]])):
    v = vals[:, j]; mask = ~np.isnan(v)
    axB.bar(x[mask] + (j - 1) * w, v[mask], w, label=pr, color=col,
            edgecolor="white", linewidth=0.5, alpha=0.92, zorder=2)
    for xi, vi in zip(x[mask], v[mask]):
        axB.text(xi + (j - 1) * w, vi + 1.8, f"{vi:.0f}", ha="center", va="bottom",
                 fontsize=7.0, fontweight="bold", color="#333333")
axB.axhline(75, color="#666666", lw=0.85, ls=":", zorder=1)
axB.text(1.0, 77.5, "75% threshold", fontsize=6.6, ha="center", va="bottom", color="#555555",
         bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))
axB.set_xticks(x); axB.set_xticklabels(analyses, fontsize=7.4)
axB.set_ylim(0, 105); axB.set_ylabel("coloc.abf PP.H4 (%)", fontsize=8.2)
axB.set_title("Colocalization posterior", fontsize=8.6, pad=9)
axB.grid(axis="y", color="#ECECEC", lw=0.5, zorder=0); axB.set_axisbelow(True)
axB.legend(fontsize=6.4, frameon=True, facecolor="white", edgecolor="#E2E5EA",
           framealpha=0.94, loc="upper right", handlelength=1.1, borderpad=0.30)
panel_label(axB, "b", x=-0.18, y=1.13)

fig.subplots_adjust(left=0.25, right=0.98, top=0.87, bottom=0.18, wspace=0.34)
save(fig, "Fig_deepresearch_summary", target_width_mm=178.0)
