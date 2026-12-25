#!/usr/bin/env python3
"""Fig10 — CPTAC-2 COAD (Vasaikar 2019) mass-spec proteogenomics corroborating
the eQTL-primary story with independent tumor proteomics.

Panels
  (a) Tumor SERPING1 protein x mRNA scatter (Pearson r, P computed in-script).
  (b) MSI-H vs MSS tumor PROTEIN (Welch t, P computed in-script).
  (c) The same contrast at mRNA level.

Loading and statistics reuse 03_Analysis/scripts/55_cptac_serping1.py verbatim
(Pearson via t-statistic + normal approximation; Welch t + normal approximation),
so the figure matches cptac_serping1_summary.txt and the manuscript (P = 0.038).
Exact scipy reference values are printed to stdout for transparency.
All inputs: data/cptac_serping1_{protein,rna,clinical}.tsv.
"""
import sys, os, csv, math, statistics as st
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save, fmt_p

DATA = "03_Analysis/data/"
INK, GRID = C["ink"], C["grid"]


def read_pairs(path, valcol):
    d = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r[valcol].strip():
                d[r["sampleId"]] = float(r[valcol])
    return d


prot = read_pairs(DATA + "cptac_serping1_protein.tsv", "protein_log2")
mrna = read_pairs(DATA + "cptac_serping1_rna.tsv", "mrna_log2")
clin = {}
with open(DATA + "cptac_serping1_clinical.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        clin[r["sampleId"]] = r["MSI_STATUS"].strip().upper()
print(f"loaded: protein={len(prot)} mRNA={len(mrna)} clinical={len(clin)} "
      f"MSI labelled={sum(1 for v in clin.values() if v)}")
print("MSI label set:", sorted({v for v in clin.values() if v}))

# ---- stats code reused from 55_cptac_serping1.py -----------------------------
def pearson(pairs):
    xs = [a for a, _ in pairs]; ys = [b for _, b in pairs]; nx = len(xs)
    mx = sum(xs) / nx; my = sum(ys) / nx
    num = sum((a - mx) * (b - my) for a, b in pairs)
    den = math.sqrt(sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys))
    return num / den if den else float("nan")


def normp(z):
    return 1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2)))


def welch_p(x, y):
    """Welch's two-sample t-test; return (t, p) — normal approximation, as in 55."""
    if len(x) < 2 or len(y) < 2:
        return (float("nan"), float("nan"))
    mx, my = st.mean(x), st.mean(y); vx, vy = st.variance(x), st.variance(y)
    se = math.sqrt(vx / len(x) + vy / len(y))
    if se == 0:
        return (float("nan"), float("nan"))
    tv = (mx - my) / se
    return (tv, 2 * normp(tv))


# ---- Q1 protein x mRNA --------------------------------------------------------
matched = [s for s in prot if s in mrna]
pairs = [(mrna[s], prot[s]) for s in matched]   # (x=mRNA, y=protein)
n = len(matched)
r = pearson(pairs)
t = r * math.sqrt((n - 2) / (1 - r * r))
p = 2 * normp(t)
r_ref, p_ref = stats.pearsonr([a for a, _ in pairs], [b for _, b in pairs])
print(f"\nQ1 protein x mRNA: n={n} PLOTTED Pearson r={r:.4f} P={p:.3g} (normal approx, as script 55/manuscript) "
      f"| exact reference r={r_ref:.4f} P={p_ref:.3g} (NOT plotted)")

# ---- MSI groups (label matching as in 55) -------------------------------------
msi_hi = [s for s in clin if clin[s] in ("MSI-H", "MSI-HY", "MSI-HIGH", "HIGH", "H")]
msi_lo = [s for s in clin if clin[s] in ("MSS", "MICROSATELLITE STABLE", "STABLE", "LOW", "MSI-L")]
xh = [prot[s] for s in msi_hi if s in prot]
xl = [prot[s] for s in msi_lo if s in prot]
tv, pv = welch_p(xh, xl)
t_ref, p_ref = stats.ttest_ind(xh, xl, equal_var=False)
print(f"Q2 protein MSI-H n={len(xh)} mean={st.mean(xh):.3f} | MSS n={len(xl)} "
      f"mean={st.mean(xl):.3f} | PLOTTED Welch t={tv:.3f} P={pv:.3g} (normal approx) "
      f"| exact reference t={t_ref:.3f} P={p_ref:.3g} (NOT plotted)")

rh = [mrna[s] for s in msi_hi if s in mrna]
rl = [mrna[s] for s in msi_lo if s in mrna]
tv_r, pv_r = welch_p(rh, rl)
t_ref_r, p_ref_r = stats.ttest_ind(rh, rl, equal_var=False)
print(f"Q3 mRNA MSI-H n={len(rh)} mean={st.mean(rh):.3f} | MSS n={len(rl)} "
      f"mean={st.mean(rl):.3f} | PLOTTED Welch t={tv_r:.3f} P={pv_r:.3g} (normal approx) "
      f"| exact reference t={t_ref_r:.3f} P={p_ref_r:.3g} (NOT plotted)")

# ================================================================ figure
fig, axes = plt.subplots(1, 3, figsize=(8.8, 3.65))
rng = np.random.default_rng(7)

# ---- (a) scatter --------------------------------------------------------------
ax = axes[0]
for s in matched:
    col = C["risk"] if clin.get(s) == "MSI-H" else (
        C["protect"] if clin.get(s) == "MSS" else C["neutral"])
    ax.plot(mrna[s], prot[s], "o", ms=3.8, color=col, alpha=0.78, mec="white", mew=0.3, zorder=3)
xs = np.array([a for a, _ in pairs]); ys = np.array([b for _, b in pairs])
slope, intercept = np.polyfit(xs, ys, 1)
xline = np.linspace(xs.min(), xs.max(), 50)
ax.plot(xline, slope * xline + intercept, color=INK, lw=1.15, zorder=2)
yspan = ys.max() - ys.min()
ax.set_ylim(ys.min() - 0.14 * yspan, ys.max() + 0.18 * yspan)
ax.text(0.035, 0.96, f"Pearson r = {r:.3f}\n{fmt_p(p)}  (n = {n})",
        transform=ax.transAxes, va="top", fontsize=7.0, color=INK, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#E2E5EA", alpha=0.94))
ax.set_xlabel("SERPING1 mRNA (log2, RNA-seq)", fontsize=8.0)
ax.set_ylabel("SERPING1 protein (log2, mass-spec)", fontsize=8.0)
ax.set_title("Tumour protein–mRNA concordance", fontsize=8.4, pad=9)
ax.grid(color=GRID, lw=0.5, zorder=0)
ax.set_axisbelow(True)
ax.legend(handles=[
    plt.Line2D([], [], marker="o", color="w", markerfacecolor=C["risk"], ms=5.2, label="MSI-H"),
    plt.Line2D([], [], marker="o", color="w", markerfacecolor=C["protect"], ms=5.2, label="MSS"),
    plt.Line2D([], [], marker="o", color="w", markerfacecolor=C["neutral"], ms=5.2, label="MSI unknown"),
], frameon=True, facecolor="white", edgecolor="#E2E5EA", framealpha=0.94,
    loc="lower right", fontsize=6.6, handlelength=1.0, borderpad=0.35)
panel_label(ax, "a", x=-0.22, y=1.16)
print(f"\npanel (a): r={r:.4f} P={p:.3g} n={n} slope={slope:.3f} intercept={intercept:.3f}")

# ---- (b)/(c) boxplots ----------------------------------------------------------
def box_panel(ax, hi, lo, ylabel, title, tv_, pv_):
    bp = ax.boxplot([hi, lo], widths=0.48, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=1.25),
                    whiskerprops=dict(color=INK, lw=0.8),
                    capprops=dict(color=INK, lw=0.8))
    for patch, col in zip(bp["boxes"], (C["risk"], C["protect"])):
        patch.set_facecolor(col); patch.set_alpha(0.38); patch.set_edgecolor(col)
    for i, (vals, col) in enumerate(zip((hi, lo), (C["risk"], C["protect"])), start=1):
        ax.plot(i + rng.uniform(-0.12, 0.12, len(vals)), vals, "o", ms=3.0,
                color=col, alpha=0.82, mec="white", mew=0.25, zorder=3)
    lo_v = min(min(hi), min(lo))
    hi_v = max(max(hi), max(lo))
    sp = hi_v - lo_v
    ax.set_ylim(lo_v - 0.08 * sp, hi_v + 0.34 * sp)
    ax.set_xticks([1, 2])
    ax.set_xticklabels([f"MSI-H\n(n = {len(hi)})", f"MSS\n(n = {len(lo)})"], fontsize=7.6)
    ax.set_ylabel(ylabel, fontsize=8.0)
    ax.set_title(title, fontsize=8.4, pad=9)
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    star = "*" if pv_ < 0.05 else "n.s."
    ax.text(0.5, 0.96, f"Welch t = {tv_:.2f}\n{fmt_p(pv_)} {star}",
            transform=ax.transAxes, ha="center", va="top", fontsize=7.1,
            color=INK, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#E2E5EA", alpha=0.94))
    print(f"panel '{title}': MSI-H n={len(hi)} mean={st.mean(hi):.3f} | "
          f"MSS n={len(lo)} mean={st.mean(lo):.3f} | t={tv_:.3f} P={pv_:.4f} {star}")


box_panel(axes[1], xh, xl, "SERPING1 protein (log2, mass-spec)",
          "MSI-H vs MSS — protein", tv, pv)
panel_label(axes[1], "b", x=-0.22, y=1.16)
box_panel(axes[2], rh, rl, "SERPING1 mRNA (log2, RNA-seq)",
          "MSI-H vs MSS — mRNA", tv_r, pv_r)
panel_label(axes[2], "c", x=-0.22, y=1.16)

fig.suptitle("CPTAC-2 COAD tumour proteogenomics (Vasaikar 2019; mass-spec proteomics)",
             fontsize=10.0, fontweight="bold", y=0.985)
plt.subplots_adjust(left=0.075, right=0.985, bottom=0.16, top=0.81, wspace=0.40)
save(fig, "Fig10_cptac_proteogenomics", target_width_mm=180.0)
