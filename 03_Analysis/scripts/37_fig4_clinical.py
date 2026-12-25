#!/usr/bin/env python3
"""Fig 6 (Fig4_SERPING1_clinical): Clinical survival and tumour-expression architecture.

(a) Kaplan-Meier overall survival in TCGA COAD/READ (n = 588, 119 events) with
    95% Greenwood confidence bands, 5-year landmark, Cox per-SD HR, and number-at-risk table.
(b) Kaplan-Meier disease-free survival in GSE14333 (n = 226, 50 events) with
    95% Greenwood confidence bands, 5-year landmark, Cox per-SD HR, and number-at-risk table.
(c) Split-raincloud distribution of SERPING1 FPKM in TCGA tumours (n = 456 patients)
    vs normal mucosa (n = 41) on log10-KDE scale.
(d) Split-raincloud distribution of SERPING1 z-score in TCGA MSI-H (n = 89) vs MSS (n = 462).
(e) Split-raincloud distribution of SERPING1 expression in GSE39582 dMMR (n = 75) vs pMMR (n = 444).
"""
import csv
import gzip
import os
import sys

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from statsmodels.duration.hazard_regression import PHReg

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_style import C, save, fmt_p

DATA = "03_Analysis/data/"
RISK, PROTECT = C["risk"], C["protect"]
INK = C["ink"]
MUTED = "#5A626E"
GRID = "#EAEFF4"


def load_km(fn, time_col, event_col, z_col, time_scale=1.0):
    t, e, z = [], [], []
    with open(fn, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                tt = float(r[time_col])
                ee = int(float(r[event_col]))
                zz = float(r[z_col])
            except (ValueError, KeyError):
                continue
            t.append(tt * time_scale)
            e.append(ee)
            z.append(zz)
    return np.array(t), np.array(e), np.array(z)


def _km_curve_ci(t, e):
    """Exact Kaplan-Meier step function + 95% Greenwood log-log CI + censoring ticks."""
    uniq = np.sort(np.unique(t))
    times = [0.0]
    surv = [1.0]
    lo = [1.0]
    hi = [1.0]
    cens_t, cens_s = [], []
    s = 1.0
    gw_sum = 0.0
    for u in uniq:
        at_risk = float(np.sum(t >= u))
        d = float(np.sum((t == u) & (e == 1)))
        c = float(np.sum((t == u) & (e == 0)))
        if d > 0:
            s *= (1.0 - d / at_risk)
            if at_risk > d:
                gw_sum += d / (at_risk * (at_risk - d))
            se = s * np.sqrt(gw_sum) if s > 0 else 0.0
            # Complementary log-log CI (stays strictly in [0, 1])
            if 0.0 < s < 1.0 and gw_sum > 0:
                se_cll = np.sqrt(gw_sum) / abs(np.log(s))
                cll = np.log(-np.log(s))
                s_lo = float(np.exp(-np.exp(cll + 1.96 * se_cll)))
                s_hi = float(np.exp(-np.exp(cll - 1.96 * se_cll)))
            else:
                s_lo = max(0.0, s - 1.96 * se)
                s_hi = min(1.0, s + 1.96 * se)
            times.append(u)
            surv.append(s)
            lo.append(s_lo)
            hi.append(s_hi)
        if c > 0:
            cens_t.append(u)
            cens_s.append(s)
    if uniq[-1] > times[-1]:
        times.append(uniq[-1])
        surv.append(s)
        lo.append(lo[-1])
        hi.append(hi[-1])
    return (np.array(times), np.array(surv), np.array(lo), np.array(hi),
            np.array(cens_t), np.array(cens_s))


def _surv_at(times, surv, t0):
    idx = np.searchsorted(times, t0, side="right") - 1
    idx = max(0, min(idx, len(surv) - 1))
    return float(surv[idx])


def _logrank_p(t1, t2, e1, e2):
    """Exact two-sample Mantel-Haenszel log-rank test P-value."""
    ev_times = np.sort(np.unique(np.concatenate([t1[e1 == 1], t2[e2 == 1]])))
    O1 = E1 = V1 = 0.0
    for u in ev_times:
        n1 = float(np.sum(t1 >= u))
        n2 = float(np.sum(t2 >= u))
        d1 = float(np.sum((t1 == u) & (e1 == 1)))
        d2 = float(np.sum((t2 == u) & (e2 == 1)))
        n = n1 + n2
        d = d1 + d2
        if n <= 1 or d == 0:
            continue
        O1 += d1
        E1 += n1 * d / n
        V1 += (n1 * n2 * d * (n - d)) / (n * n * (n - 1))
    chi2 = ((O1 - E1) ** 2) / V1 if V1 > 0 else 0.0
    return float(stats.chi2.sf(chi2, 1))


def cox_per_sd(t, e, z):
    """Exact Cox PH HR per SD of exposure (Efron ties, matching lifelines/R)."""
    zs = (z - z.mean()) / z.std(ddof=1)
    res = PHReg(t, zs[:, None], status=e, ties="efron").fit()
    return float(np.exp(res.params[0])), float(res.pvalues[0])


def draw_km(ax, ax_risk, t, e, z, xlabel, title, hr, hr_p, metric_tag):
    hi = z >= np.median(z)
    pv = _logrank_p(t[hi], t[~hi], e[hi], e[~hi])
    s5 = {}
    for grp, key, col in [(False, "low", PROTECT), (True, "high", RISK)]:
        kt, ks, klo, khi, ct, cs = _km_curve_ci(t[hi == grp], e[hi == grp])
        ax.fill_between(kt, klo, khi, step="post", color=col, alpha=0.14, lw=0, zorder=1)
        ax.step(kt, ks, where="post", color=col, lw=1.75, zorder=3)
        if len(ct):
            ax.plot(ct, cs, "|", color=col, ms=3.8, mew=0.80, alpha=0.85, zorder=4)
        s5[key] = _surv_at(kt, ks, 60.0) * 100.0

    # 5-year (60-month) survival landmark reference
    ax.axvline(60.0, color="#9AA3AE", lw=0.8, ls=":", zorder=1)
    ax.text(61.5, 0.96, "5 yr", fontsize=6.4, color=MUTED, va="top", ha="left", style="italic")

    xmax = 148.0
    xticks = [0, 24, 48, 72, 96, 120, 144]
    ax.set_xlim(0, xmax)
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(x) for x in xticks], fontsize=7.2)
    ax.set_ylim(0.0, 1.04)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticklabels(["0.0", "0.2", "0.4", "0.6", "0.8", "1.0"], fontsize=7.2)
    ax.set_xlabel(xlabel, fontsize=7.7, labelpad=2.5)
    ax.set_ylabel("Survival probability", fontsize=7.8)
    ax.set_title(title, fontsize=8.3, loc="left", pad=7, color=INK)
    ax.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    ax.set_axisbelow(True)

    # Crisp stat card with 5-year survival readout
    stat_txt = (
        f"Log-rank {fmt_p(pv)}\n"
        f"Cox HR = {hr:.3f}/SD ({fmt_p(hr_p)})\n"
        f"5-yr {metric_tag}: {s5['high']:.0f}% vs {s5['low']:.0f}%"
    )
    ax.text(0.03, 0.05, stat_txt, transform=ax.transAxes, va="bottom", ha="left",
            fontsize=6.75, color=INK, linespacing=1.30,
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#D5DCE6", alpha=0.95),
            zorder=5)

    # Compact Number-at-risk table aligned directly below x-ticks
    ax_risk.set_xlim(0, xmax)
    ax_risk.set_ylim(-0.5, 1.65)
    ax_risk.axis("off")
    ax_risk.text(-10.5, 1.50, "No. at risk", fontsize=6.2, fontweight="bold",
                 color=MUTED, va="center", ha="right", clip_on=False)
    for yrow, grp, lbl, col in ((0.95, False, "Low", PROTECT), (0.12, True, "High", RISK)):
        ax_risk.text(-10.5, yrow, lbl, fontsize=6.4, fontweight="bold",
                     color=col, va="center", ha="right", clip_on=False)
        t_g = t[hi == grp]
        for tk in xticks:
            n_at = int(np.sum(t_g >= tk))
            ax_risk.text(tk, yrow, f"{n_at}", fontsize=6.4, color=INK,
                         va="center", ha="center")


def draw_raincloud(ax, groups, labels, ylabel, title, stats_note, colors,
                   log_scale=False, seed_base=100):
    """Split-raincloud: outward KDE half-violin + inward jittered dots + sleek IQR capsule."""
    rng = np.random.default_rng(seed_base)
    xs = [0.0, 1.0]
    sides = [-1.0, 1.0]  # group 0 violin on left, group 1 violin on right

    medians = []
    for i, (arr, x0, side, col) in enumerate(zip(groups, xs, sides, colors)):
        arr = np.asarray(arr, dtype=float)
        if log_scale:
            tvals = np.log10(arr[arr > 0])
            lo_q, hi_q = np.percentile(tvals, [0.5, 99.5])
            grid = np.linspace(lo_q - 0.12, hi_q + 0.12, 180)
            kde = stats.gaussian_kde(tvals, bw_method="scott")
            dens = kde(grid)
            dens = dens / dens.max() * 0.34
            y_poly = 10.0 ** grid
        else:
            lo_q, hi_q = np.percentile(arr, [0.5, 99.5])
            pad = 0.06 * (hi_q - lo_q)
            grid = np.linspace(lo_q - pad, hi_q + pad, 180)
            kde = stats.gaussian_kde(arr, bw_method="scott")
            dens = kde(grid)
            dens = dens / dens.max() * 0.34
            y_poly = grid

        # Half-violin density on outer side
        x_curve = x0 + side * (0.055 + dens)
        ax.fill_betweenx(y_poly, x0 + side * 0.055, x_curve,
                         facecolor=col, alpha=0.26, edgecolor="none", zorder=2)
        ax.plot(x_curve, y_poly, color=col, lw=1.05, alpha=0.88, zorder=3)

        # Jittered individual samples on inner side
        jit = -side * rng.uniform(0.08, 0.25, size=len(arr))
        ax.scatter(x0 + jit, arr, s=5.5, color=col, alpha=0.24,
                   edgecolors="none", linewidths=0, zorder=2)

        # Sleek IQR capsule + whiskers + median white dot + mean diamond
        q25, med, q75 = np.percentile(arr, [25, 50, 75])
        iqr = q75 - q25
        w_lo = float(np.min(arr[arr >= q25 - 1.5 * iqr])) if np.any(arr >= q25 - 1.5 * iqr) else q25
        w_hi = float(np.max(arr[arr <= q75 + 1.5 * iqr])) if np.any(arr <= q75 + 1.5 * iqr) else q75
        ax.plot([x0, x0], [w_lo, w_hi], color=INK, lw=0.85, zorder=4)
        ax.plot([x0, x0], [q25, q75], color=col, lw=4.2, solid_capstyle="round", zorder=5)
        ax.scatter(x0, med, s=24, facecolor="white", edgecolor=INK, linewidths=1.0, zorder=6)
        medians.append(med)

    # Subtle dashed median shift connector between the two groups
    ax.plot(xs, medians, color=INK, lw=0.95, ls="--", alpha=0.55, zorder=4)

    ax.set_xlim(-0.52, 1.52)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=7.3, color=INK)
    ax.tick_params(axis="x", length=0, pad=4)
    ax.set_ylabel(ylabel, fontsize=7.7)
    ax.tick_params(axis="y", labelsize=7.2)
    ax.set_title(title, fontsize=8.1, loc="left", pad=7, color=INK)
    ax.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    ax.set_axisbelow(True)

    if log_scale:
        ax.set_yscale("log")
        ymin = max(min(np.min(g) for g in groups) * 0.60, 0.8)
        ymax_data = max(np.max(g) for g in groups)
        ax.set_ylim(ymin, ymax_data * 9.5)
        y_brk = ymax_data * 2.15
        y_tip = ymax_data * 1.65
        ax.plot([0, 0, 1, 1], [y_tip, y_brk, y_brk, y_tip], color="#7A8491", lw=0.75, zorder=4)
        ax.text(0.5, y_brk * 1.18, stats_note, ha="center", va="bottom",
                fontsize=6.6, color=INK, linespacing=1.22)
    else:
        lo = min(np.min(g) for g in groups)
        hi = max(np.max(g) for g in groups)
        span = hi - lo
        ax.set_ylim(lo - 0.06 * span, hi + 0.34 * span)
        y_brk = hi + 0.08 * span
        y_tip = hi + 0.04 * span
        ax.plot([0, 0, 1, 1], [y_tip, y_brk, y_brk, y_tip], color="#7A8491", lw=0.75, zorder=4)
        ax.text(0.5, y_brk + 0.03 * span, stats_note, ha="center", va="bottom",
                fontsize=6.6, color=INK, linespacing=1.22)


# ---- Load KM data (a, b) ----------------------------------------------------
t1, e1, z1 = load_km(DATA + "cbioportal_serping1.tsv", "OS_months", "OS_event", "SERPING1_z")
t2, e2, z2 = load_km(DATA + "gse14333_serping1.tsv", "dfs_time", "dfs_cens", "SERPING1")
ev2 = (e2 == 0).astype(int)  # dfs_cens: 0=event, 1=censored

hr1, p1 = cox_per_sd(t1, e1, z1)
hr2, p2 = cox_per_sd(t2, ev2, z2)
print(f"Cox per-SD check: TCGA HR={hr1:.4f} (P={p1:.4f}) | GSE14333 HR={hr2:.4f} (P={p2:.4f})")
assert abs(hr1 - 1.153) < 0.005, f"TCGA HR {hr1} deviates from 1.153"
assert abs(hr2 - 1.537) < 0.005, f"GSE14333 HR {hr2} deviates from 1.537"

# ---- Load expression contrasts (c, d, e) ------------------------------------
_by_pat, normal = {}, []
with open(DATA + "serping1_tumor_normal.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["group"] == "Tumor":
            _by_pat.setdefault(r["sample"][:12], []).append(float(r["SERPING1_FPKM"]))
        else:
            normal.append(float(r["SERPING1_FPKM"]))
tumor = np.array([np.mean(v) for v in _by_pat.values()])
normal = np.array(normal)
lfc = np.log2(np.median(tumor) / np.median(normal))
_, p_tn = stats.mannwhitneyu(tumor, normal, alternative="two-sided")

z, msi = [], []
with open(DATA + "serping1_subtypes.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["msi"] == "":
            continue
        z.append(float(r["SERPING1_z"]))
        msi.append(float(r["msi"]))
z = np.array(z)
msi = np.array(msi)
mh = z[msi >= 0.4]
ms = z[msi < 0.4]
_, p_tcga = stats.mannwhitneyu(mh, ms, alternative="two-sided")

_src = {}
with gzip.open("02_Data/GEO/GSE39582_series_matrix.txt.gz", "rt", errors="ignore") as _f:
    _gsms = []
    for _line in _f:
        if _line.startswith("!Sample_geo_accession"):
            _gsms = [v.strip('"') for v in _line.rstrip().split("\t")[1:]]
        if _line.startswith("!Sample_source_name_ch1"):
            _src = dict(zip(_gsms, [v.strip('"') for v in _line.rstrip().split("\t")[1:]]))
            break
gv, gm = [], []
with open(DATA + "gse39582_serping1.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["mmr"] in ("dMMR", "pMMR") and "non tumoral" not in _src.get(r.get("sample", ""), "").lower():
            gv.append(float(r["SERPING1"]))
            gm.append(r["mmr"])
gv = np.array(gv)
gm = np.array(gm)
dmmr = gv[gm == "dMMR"]
pmmr = gv[gm == "pMMR"]
_, p_gse = stats.mannwhitneyu(dmmr, pmmr, alternative="two-sided")

# ============================ Figure Layout ==================================
fig = plt.figure(figsize=(7.45, 6.45), facecolor="white")

# Top row: KM panels + aligned number-at-risk tables
ax_a = fig.add_axes([0.100, 0.590, 0.388, 0.300])
ax_a_rk = fig.add_axes([0.100, 0.470, 0.388, 0.068])
ax_b = fig.add_axes([0.585, 0.590, 0.388, 0.300])
ax_b_rk = fig.add_axes([0.585, 0.470, 0.388, 0.068])

# Bottom row: 3 evenly spaced split-rainclouds
ax_c = fig.add_axes([0.100, 0.075, 0.236, 0.315])
ax_d = fig.add_axes([0.418, 0.075, 0.236, 0.315])
ax_e = fig.add_axes([0.737, 0.075, 0.236, 0.315])

# Exact aligned panel labels
fig.text(0.012, 0.935, "a", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.505, 0.935, "b", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.012, 0.432, "c", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.340, 0.432, "d", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.662, 0.432, "e", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)

# Shared KM legend neatly centered in top header band
fig.legend(
    handles=[
        Line2D([0], [0], color=RISK, lw=2.0, label="SERPING1-high (≥ median)  ± 95% CI"),
        Line2D([0], [0], color=PROTECT, lw=2.0, label="SERPING1-low (< median)  ± 95% CI"),
    ],
    loc="upper center", bbox_to_anchor=(0.530, 0.992), ncol=2, frameon=True,
    facecolor="#FAFBFD", edgecolor="#DFE4EA", fontsize=7.3, handlelength=1.6,
    columnspacing=1.8, borderpad=0.36,
)

draw_km(ax_a, ax_a_rk, t1, e1, z1, "Overall survival (months)",
        f"TCGA COAD/READ (n = {len(t1)}, {int(e1.sum())} events)", hr1, p1, "OS")
draw_km(ax_b, ax_b_rk, t2, ev2, z2, "Disease-free survival (months)",
        f"GSE14333 (n = {len(t2)}, {int(ev2.sum())} events)", hr2, p2, "DFS")

draw_raincloud(
    ax_c, [tumor, normal], [f"Tumour\n(n = {len(tumor)})", f"Normal\n(n = {len(normal)})"],
    "SERPING1 (FPKM, log)", "TCGA tumour vs normal",
    f"$\\log_2\\mathrm{{FC}} = {lfc:.2f}$\n{fmt_p(p_tn)}",
    [RISK, PROTECT], log_scale=True, seed_base=101,
)
draw_raincloud(
    ax_d, [ms, mh], [f"MSS\n(n = {len(ms)})", f"MSI-H\n(n = {len(mh)})"],
    "SERPING1 (z-score)", "TCGA MSI status",
    f"MSI-H {np.median(mh):.2f} vs MSS {np.median(ms):.2f}\n{fmt_p(p_tcga)}".replace("-", "−").replace("MSI−H", "MSI-H"),
    [PROTECT, RISK], log_scale=False, seed_base=102,
)
draw_raincloud(
    ax_e, [pmmr, dmmr], [f"pMMR\n(n = {len(pmmr)})", f"dMMR\n(n = {len(dmmr)})"],
    "SERPING1 (expression)", "GSE39582 MMR status",
    f"dMMR {np.median(dmmr):.2f} vs pMMR {np.median(pmmr):.2f}\n{fmt_p(p_gse)}",
    [PROTECT, RISK], log_scale=False, seed_base=103,
)

save(fig, "Fig4_SERPING1_clinical", target_width_mm=178.0)
print("n/events: TCGA %d/%d, GSE14333 %d/%d" % (len(t1), int(e1.sum()), len(t2), int(ev2.sum())))
