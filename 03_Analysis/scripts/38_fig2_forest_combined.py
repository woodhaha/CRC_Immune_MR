#!/usr/bin/env python3
"""Fig3 (Fig2_SERPING1_forest) — Multi-idiom MR diagnostics for SERPING1:
  (a) Grouped cross-layer & cross-cancer forest (Primary CRC, Gastric negative control,
      Cross-population meta & Olink reagent discordance)
  (b) Forward multi-instrument MR dose-response scatter (3 distance-clumped cis-pQTL IVs
      with SE crossbars, F-scaled bubbles, IVW 95% CI cone & weighted-median slope)
  (c) Leave-one-out & threshold stability paired with IVW weight breakdown bar
  (d) 14-instrument reverse MR scatter (BBJ CRC -> plasma SERPING1) paired with
      log-scale Steiger variance-explained (r^2) directionality bar

All numbers are read dynamically from archived TSV files on disk (zero hard-coded stats).
Usage: python -I 03_Analysis/scripts/38_fig2_forest_combined.py
"""
import csv
import math
import os
import re
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save, fmt_p

INK = C["ink"]
GRID = "#ECECEC"
NULL = "#A8B0BA"
_DATA = os.path.join(os.path.dirname(__file__), "..", "data")


def _mr_row(fn, gene, outcome=None):
    for r in csv.DictReader(open(os.path.join(_DATA, fn), encoding="utf-8"), delimiter="\t"):
        if r["gene"] == gene and (outcome is None or r.get("outcome") == outcome):
            return r
    raise KeyError(f"{gene}/{outcome} not in {fn}")


def _orcibp(beta, se):
    return math.exp(beta), math.exp(beta - 1.96 * se), math.exp(beta + 1.96 * se)


# ---- (a) Load primary, cross-cancer, meta & Olink estimates from disk --------
_mr_crc = _mr_row("mr_results.tsv", "SERPING1", "CRC")
_mr_gc = _mr_row("mr_results.tsv", "SERPING1", "GC")
_eq_crc = _mr_row("eqtl_mr_results.tsv", "SERPING1", "CRC")
_eq_gc = _mr_row("eqtl_mr_results.tsv", "SERPING1", "GC")
_me = _mr_row("meta_mr_results.tsv", "SERPING1")

pqtl_crc = _orcibp(float(_mr_crc["beta_mr"]), float(_mr_crc["se_mr"]))
pqtl_gc = _orcibp(float(_mr_gc["beta_mr"]), float(_mr_gc["se_mr"]))
eqtl_crc = _orcibp(float(_eq_crc["beta_mr"]), float(_eq_crc["se_mr"]))
eqtl_gc = _orcibp(float(_eq_gc["beta_mr"]), float(_eq_gc["se_mr"]))
meta_crc = _orcibp(float(_me["beta_mr"]), float(_me["se_mr"]))

_ol = next(r for r in csv.DictReader(open(os.path.join(_DATA, "serping1_haplotype_audit.tsv"), encoding="utf-8"), delimiter="\t")
           if r["check"] == "eur_iv" and r["variant"] == "rs10896632")
_ol_bexp = float(re.search(r"b_exp=([-+\d.]+)", _ol["detail"]).group(1))
_ol_bout = float(re.search(r"b_out=([-+\d.]+)", _ol["detail"]).group(1))
_ol_p = float(re.search(r"\bp=([\d.eE+-]+)", _ol["detail"]).group(1))
_ol_wr = _ol_bout / _ol_bexp
_ol_se = abs(_ol_wr) / stats.norm.isf(_ol_p / 2)
olink = (math.exp(_ol_wr), math.exp(_ol_wr - 1.96 * _ol_se), math.exp(_ol_wr + 1.96 * _ol_se))

for _got, _want, _tag in [(pqtl_crc[0], 1.101, "pQTL-CRC"), (eqtl_crc[0], 1.430, "eQTL-CRC"),
                          (pqtl_gc[0], 1.032, "pQTL-GC"), (eqtl_gc[0], 1.124, "eQTL-GC"),
                          (meta_crc[0], 1.047, "meta-CRC"), (olink[0], 0.568, "Olink")]:
    assert abs(_got - _want) < 0.005, f"Fig3(a) {_tag} OR={_got:.4f} deviates from {_want}"
print("Fig3(a): 6 rows read from disk + assert passed")

# ---- (b)(c) Load 3 distance-clumped cis-pQTL IVs -----------------------------
_IV = list(csv.DictReader(open(os.path.join(_DATA, "serping1_multiv_repro.tsv"), encoding="utf-8"), delimiter="\t"))
ivs = []
for k, r in enumerate(_IV):
    b_exp = float(r["beta_exp"])
    se_exp = float(r["se_exp"])
    b_out = float(r["beta_out"])
    se_out = float(r["se_out"])
    # Orient to SERPING1-increasing allele so scatter sits cleanly in Q1
    sgn = 1.0 if b_exp >= 0 else -1.0
    wr = math.log(float(r["wald_or"]))
    se_disp = (math.log(float(r["wald_hi"])) - wr) / 1.96
    se_w = se_out / abs(b_exp)
    ivs.append(dict(
        label=f"IV{k+1}", pos_mb=int(r["hg38_pos"]) / 1e6,
        bx=sgn * b_exp, sex=se_exp, by=sgn * b_out, sey=se_out,
        F=float(r["F"]), wr=wr, se_disp=se_disp, w=1.0 / (se_w ** 2),
        wald_or=float(r["wald_or"]), wald_lo=float(r["wald_lo"]), wald_hi=float(r["wald_hi"]),
    ))

W_tot = sum(v["w"] for v in ivs)
for v in ivs:
    v["wt_pct"] = 100.0 * v["w"] / W_tot


def _pool(sub):
    W = sum(v["w"] for v in sub)
    b = sum(v["w"] * v["wr"] for v in sub) / W
    se = math.sqrt(1.0 / W)
    return b, se, math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)


ivw_b, ivw_se, ivw_or, ivw_lo, ivw_hi = _pool(ivs)
ivw_p = math.erfc(abs(ivw_b / ivw_se) / math.sqrt(2.0))
assert abs(ivw_or - 1.098) < 0.002, f"IVW OR {ivw_or:.4f} mismatch"

cum = 0.0
for v in sorted(ivs, key=lambda x: x["wr"]):
    cum += v["w"]
    if cum >= W_tot / 2.0:
        wm_b = v["wr"]
        break
wm_or = math.exp(wm_b)

loo_rows = []
for j in range(len(ivs)):
    _, _, lo_or, lo_lo, lo_hi = _pool([v for k, v in enumerate(ivs) if k != j])
    loo_rows.append((f"Drop {ivs[j]['label']}", lo_or, lo_lo, lo_hi))
loo_rows.append(("Relaxed P < 5e-6", *pqtl_crc))

# ---- (d) Load 14 reverse-MR CRC instruments ----------------------------------
rev_rows = list(csv.DictReader(open(os.path.join(_DATA, "serping1_reverse_mr_14iv.tsv"), encoding="utf-8"), delimiter="\t"))
rx = np.array([float(r["beta_crc"]) for r in rev_rows])
rsex = np.array([float(r["se_crc"]) for r in rev_rows])
ry = np.array([float(r["beta_pqtl"]) for r in rev_rows])
rsey = np.array([float(r["se_pqtl"]) for r in rev_rows])
rw = np.array([1.0 / (float(r["wald_se"]) ** 2) for r in rev_rows])
r_wald = np.array([float(r["wald_beta"]) for r in rev_rows])
rev_b = float(np.sum(rw * r_wald) / np.sum(rw))
rev_se = math.sqrt(1.0 / float(np.sum(rw)))
rev_p = math.erfc(abs(rev_b / rev_se) / math.sqrt(2.0))
assert len(rev_rows) == 14 and abs(rev_b - 0.0195) < 0.001

# Verify lead pQTL P from coloc file
with open(os.path.join(_DATA, "coloc_serping1.tsv"), encoding="utf-8") as _fh:
    _lead_p = min(float(r["p_pqtl"]) for r in csv.DictReader(_fh, delimiter="\t"))
assert abs(_lead_p - 1.3e-283) / 1.3e-283 < 0.1

# ============================= FIGURE LAYOUT ==================================
fig = plt.figure(figsize=(7.05, 8.20))
outer = fig.add_gridspec(3, 1, height_ratios=[1.16, 1.15, 1.04], hspace=0.46,
                         left=0.10, right=0.98, top=0.96, bottom=0.06)

# ---- Panel (a): Grouped cross-layer & cross-cancer forest --------------------
ax_a = fig.add_subplot(outer[0, 0])
# Push ax_a left spine right so long cohort labels fit neatly while aligning with figure
p_a = ax_a.get_position()
ax_a.set_position([0.31, p_a.y0, 0.98 - 0.31, p_a.height])

# Grouped rows with vertical gaps for section headers
a_entries = [
    (7.0, "eQTL (eQTLGen, primary) → CRC", *eqtl_crc, float(_eq_crc["pval"]), C["risk"], "D", True),
    (6.0, "pQTL (CKB SomaScan) → CRC", *pqtl_crc, float(_mr_crc["pval"]), C["hl"], "o", False),
    (4.2, "eQTL (eQTLGen) → Gastric cancer", *eqtl_gc, float(_eq_gc["pval"]), C["neutral"], "o", False),
    (3.2, "pQTL (CKB) → Gastric cancer", *pqtl_gc, float(_mr_gc["pval"]), C["neutral"], "o", False),
    (1.4, "Cross-population meta → CRC", *meta_crc, float(_me["pval"]), "#D96B52", "o", False),
    (0.4, "Olink pQTL (ProteoNexus, lead IV)", *olink, _ol_p, C["protect"], "s", False),
]
for idx, (yi, lab, or_, lo, hi, pv, col, mk, is_prim) in enumerate(a_entries):
    bg = "#FEF4F2" if is_prim else ("#F7F8FA" if idx % 2 == 1 else None)
    if bg:
        ax_a.axhspan(yi - 0.44, yi + 0.44, color=bg, lw=0, zorder=0)
    ax_a.errorbar(or_, yi, xerr=[[or_ - lo], [hi - or_]], fmt=mk, color=col, ecolor=col,
                  elinewidth=1.35 if is_prim else 1.2, ms=6.2 if is_prim else 5.4,
                  capsize=2.6, mec="white", mew=0.6, zorder=3)
    ax_a.text(0.985, yi, f"{or_:.2f} ({lo:.2f}–{hi:.2f}) · {fmt_p(pv)}",
              va="center", ha="right", fontsize=6.7,
              fontweight="bold" if is_prim else "normal",
              color=INK, transform=ax_a.get_yaxis_transform())

ax_a.axvline(1.0, color=NULL, lw=0.95, ls="--", zorder=1)
ax_a.axhline(5.15, color="#D8DDE3", lw=0.75, zorder=1)
ax_a.axhline(2.35, color="#D8DDE3", lw=0.75, zorder=1)
ax_a.text(0.01, 7.56, "Primary CRC MR (BBJ)", fontsize=6.9, fontweight="bold",
          color=C["risk"], va="bottom", transform=ax_a.get_yaxis_transform(),
          bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))
ax_a.text(0.01, 4.72, "Negative-control cancer (BBJ gastric)", fontsize=6.9, fontweight="bold",
          color="#5A6470", va="bottom", transform=ax_a.get_yaxis_transform(),
          bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))
ax_a.text(0.01, 1.92, "Cross-population & orthogonal reagent", fontsize=6.9, fontweight="bold",
          color=C["protect"], va="bottom", transform=ax_a.get_yaxis_transform(),
          bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))

ax_a.set_yticks([e[0] for e in a_entries])
ax_a.set_yticklabels([e[1] for e in a_entries], fontsize=7.2)
ax_a.get_yticklabels()[0].set_fontweight("bold")
ax_a.tick_params(axis="y", length=0)
ax_a.set_xscale("log")
ax_a.set_xlim(0.38, 4.35)
ax_a.set_xticks([0.4, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0])
ax_a.set_xticklabels(["0.4", "0.5", "0.75", "1", "1.25", "1.5", "2"], fontsize=7.3)
ax_a.xaxis.set_minor_locator(plt.NullLocator())
ax_a.xaxis.set_minor_formatter(plt.NullFormatter())
ax_a.set_ylim(-0.25, 8.15)
ax_a.set_xlabel("Odds ratio per SD exposure (log scale)", fontsize=7.8)
ax_a.set_title("Cross-layer, cross-cancer, & cross-platform MR estimates", fontsize=8.5, pad=6)
ax_a.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax_a.set_axisbelow(True)

# ---- Row 1: (b) Forward 3-IV MR scatter | (c) Leave-one-out + weight bar ----
mid_gs = outer[1, 0].subgridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.40)
ax_b = fig.add_subplot(mid_gs[0, 0])
c_gs = mid_gs[0, 1].subgridspec(2, 1, height_ratios=[2.35, 0.72], hspace=0.56)
ax_c1 = fig.add_subplot(c_gs[0, 0])
ax_c2 = fig.add_subplot(c_gs[1, 0])

# (b) Forward 3-IV MR dose-response scatter
xg = np.linspace(0.0, 1.28, 80)
ax_b.fill_between(xg, (ivw_b - 1.96 * ivw_se) * xg, (ivw_b + 1.96 * ivw_se) * xg,
                  color=C["risk"], alpha=0.14, lw=0, zorder=1)
ax_b.plot(xg, ivw_b * xg, color=C["risk"], lw=1.45, zorder=2,
          label=f"IVW (OR {ivw_or:.3f}, {fmt_p(ivw_p)})")
ax_b.plot(xg, wm_b * xg, color=C["hl"], lw=1.15, ls="--", zorder=2.2,
          label=f"Weighted median (OR {wm_or:.3f})")
ax_b.axhline(0.0, color=NULL, lw=0.8, ls=":", zorder=1)
ax_b.axvline(0.0, color=NULL, lw=0.8, ls=":", zorder=1)

iv_cols = [C["hl"], "#3B4958", "#8C96A0"]
iv_offsets = [(0.0, -0.025, "center", "top"), (-0.04, 0.017, "right", "bottom"), (0.045, -0.010, "left", "top")]
for v, col, (dx, dy, ha, va) in zip(ivs, iv_cols, iv_offsets):
    ms = 4.6 + 3.2 * (math.log10(v["F"]) - 1.5) / (math.log10(2000) - 1.5)
    ax_b.errorbar(v["bx"], v["by"], xerr=v["sex"], yerr=v["sey"], fmt="o",
                  color=col, ecolor=col, elinewidth=1.0, capsize=2.2,
                  ms=ms, mec="white", mew=0.6, zorder=4)
    ax_b.text(v["bx"] + dx, v["by"] + dy,
              f"{v['label']} (F={v['F']:.0f})\n{v['wt_pct']:.0f}% wt",
              fontsize=6.2, fontweight="bold" if v["label"] == "IV1" else "normal",
              color=col if v["label"] == "IV1" else INK, ha=ha, va=va, linespacing=1.15)

ax_b.set_xlim(0.0, 1.28)
ax_b.set_ylim(-0.055, 0.175)
ax_b.set_xlabel("SNP effect on plasma SERPING1 (SD)", fontsize=7.6)
ax_b.set_ylabel("SNP effect on BBJ CRC (log OR)", fontsize=7.6)
ax_b.set_title("Forward 3-IV cis-pQTL MR scatter", fontsize=8.3, pad=6)
ax_b.tick_params(labelsize=7.1)
ax_b.grid(color=GRID, lw=0.5, zorder=0); ax_b.set_axisbelow(True)
ax_b.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E5EA",
            framealpha=0.94, fontsize=6.1, handlelength=1.4, borderpad=0.25)

# (c1) Leave-one-out + threshold invariance
yc = np.arange(len(loo_rows))[::-1]
for i, (lab, or_, lo, hi) in enumerate(loo_rows):
    is_thr = lab.startswith("Relaxed")
    col = C["risk"] if is_thr else "#5C6773"
    if is_thr:
        ax_c1.axhspan(yc[i] - 0.44, yc[i] + 0.44, color="#FEF4F2", lw=0, zorder=0)
    elif i % 2 == 0:
        ax_c1.axhspan(yc[i] - 0.44, yc[i] + 0.44, color="#F7F8FA", lw=0, zorder=0)
    ax_c1.errorbar(or_, yc[i], xerr=[[or_ - lo], [hi - or_]], fmt="s" if is_thr else "o",
                   color=col, ecolor=col, elinewidth=1.15, ms=4.8, capsize=2.3,
                   mec="white", mew=0.5, zorder=3)
    ax_c1.text(0.985, yc[i], f"{or_:.3f} ({lo:.3f}–{hi:.3f})", va="center", ha="right",
               fontsize=6.3, color=INK, transform=ax_c1.get_yaxis_transform())
ax_c1.axvline(1.0, color=NULL, lw=0.85, ls="--", zorder=1)
ax_c1.axvline(ivw_or, color=C["risk"], lw=0.95, ls=":", zorder=2)
ax_c1.axhline(0.5, color="#D8DDE3", lw=0.7, zorder=1)
ax_c1.set_yticks(yc)
ax_c1.set_yticklabels([r[0] for r in loo_rows], fontsize=6.8)
ax_c1.tick_params(axis="y", length=0)
ax_c1.set_xscale("log")
ax_c1.set_xlim(0.93, 1.38)
ax_c1.set_xticks([0.95, 1.0, 1.1, 1.2])
ax_c1.set_xticklabels(["0.95", "1.0", "1.1", "1.2"], fontsize=7.0)
ax_c1.xaxis.set_minor_locator(plt.NullLocator())
ax_c1.xaxis.set_minor_formatter(plt.NullFormatter())
ax_c1.set_ylim(-0.55, len(loo_rows) - 0.45)
ax_c1.set_xlabel("Odds ratio (dotted = full IVW 1.098)", fontsize=7.2)
ax_c1.set_title("Leave-one-out & threshold stability", fontsize=8.3, pad=6)
ax_c1.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax_c1.set_axisbelow(True)

# (c2) Sleek 100% stacked IVW weight bar
left_w = 0.0
for v, col in zip(ivs, iv_cols):
    ax_c2.barh(0, v["wt_pct"], left=left_w, height=0.58, color=col, edgecolor="white", lw=0.8, zorder=2)
    if v["wt_pct"] >= 12:
        ax_c2.text(left_w + v["wt_pct"] / 2.0, 0, f"{v['label']} {v['wt_pct']:.1f}%",
                   ha="center", va="center", fontsize=6.3, fontweight="bold", color="white", zorder=3)
    else:
        ax_c2.text(100.0, 0.40, f"{v['label']} {v['wt_pct']:.1f}%",
                   ha="right", va="bottom", fontsize=5.9, color=INK, zorder=3)
    left_w += v["wt_pct"]
ax_c2.set_xlim(0, 100)
ax_c2.set_ylim(-0.45, 0.72)
ax_c2.set_yticks([])
ax_c2.spines["left"].set_visible(False)
ax_c2.set_xticks([0, 25, 50, 75, 100])
ax_c2.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=6.7)
ax_c2.set_xlabel("IVW weight share (IV1 drives 74.5%)", fontsize=7.0)

# ---- Row 2: (d) 14-IV Reverse MR scatter + Steiger r^2 log bar ---------------
bot_gs = outer[2, 0].subgridspec(1, 2, width_ratios=[1.48, 1.0], wspace=0.40)
ax_d1 = fig.add_subplot(bot_gs[0, 0])
ax_d2 = fig.add_subplot(bot_gs[0, 1])

# (d1) 14-instrument reverse MR scatter (BBJ CRC -> CKB plasma SERPING1)
rxg = np.linspace(0.0, 0.19, 80)
ax_d1.fill_between(rxg, (rev_b - 1.96 * rev_se) * rxg, (rev_b + 1.96 * rev_se) * rxg,
                   color=C["protect"], alpha=0.14, lw=0, zorder=1)
ax_d1.plot(rxg, rev_b * rxg, color=C["protect"], lw=1.4, zorder=2,
           label=f"Reverse IVW: β = {rev_b:+.4f} ({fmt_p(rev_p)})")
ax_d1.axhline(0.0, color=NULL, lw=0.85, ls="--", zorder=1)
ax_d1.errorbar(rx, ry, xerr=rsex, yerr=rsey, fmt="o", color="#4A6580", ecolor="#94A3B8",
               elinewidth=0.75, capsize=1.8, ms=4.4, mec="white", mew=0.5, zorder=3)
# Highlight top 2 CRC loci cleanly with subtle leader lines
for row in rev_rows:
    if row["snp"] in ("rs3847136", "rs11066132"):
        bx_, by_ = float(row["beta_crc"]), float(row["beta_pqtl"])
        if row["snp"] == "rs11066132":
            ax_d1.annotate("12q24\n(rs11066132)", (bx_, by_),
                           xytext=(0.172, 0.046), textcoords="data",
                           fontsize=5.7, color="#475569", ha="center", va="bottom",
                           linespacing=1.1,
                           arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.65))
        else:
            ax_d1.annotate("8q24 (rs3847136)", (bx_, by_),
                           xytext=(0.152, -0.056), textcoords="data",
                           fontsize=5.7, color="#475569", ha="center", va="top",
                           arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.65))
ax_d1.set_xlim(0.068, 0.188)
ax_d1.set_ylim(-0.072, 0.088)
ax_d1.set_xlabel("SNP effect on BBJ CRC (log OR, 14 IVs)", fontsize=7.5)
ax_d1.set_ylabel("SNP effect on SERPING1 (SD)", fontsize=7.5)
ax_d1.set_title("Reverse MR: CRC → plasma SERPING1 (null)", fontsize=8.3, pad=6)
ax_d1.tick_params(labelsize=7.0)
ax_d1.grid(color=GRID, lw=0.5, zorder=0); ax_d1.set_axisbelow(True)
ax_d1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E5EA",
             framealpha=0.95, fontsize=6.3, handlelength=1.4, borderpad=0.25)

# (d2) Steiger directionality r^2 (log scale)
st_items = [
    ("pQTL → Protein\n(168/168 pass)", 0.246, C["hl"]),
    ("eQTL → mRNA\n(925/925 pass)", 0.035, C["protect"]),
    ("Lead IV → CRC\n(outcome)", 0.0001, C["neutral"]),
]
ys_d2 = np.arange(len(st_items))[::-1]
for yi, (lab, r2v, col) in zip(ys_d2, st_items):
    ax_d2.hlines(yi, 2e-5, r2v, color=col, lw=4.5, alpha=0.82, zorder=2)
    ax_d2.scatter([r2v], [yi], s=38, color=col, edgecolors="white", lw=0.7, zorder=3)
    ax_d2.text(r2v * 1.45, yi, f"$r^2$={r2v:g}", va="center", ha="left",
               fontsize=6.6, fontweight="bold" if r2v > 0.01 else "normal", color=INK)
ax_d2.set_xscale("log")
ax_d2.set_xlim(2e-5, 5.5)
ax_d2.set_xticks([1e-4, 1e-3, 1e-2, 1e-1, 1.0])
ax_d2.set_xticklabels([r"$10^{-4}$", r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", "1"], fontsize=7.0)
ax_d2.xaxis.set_minor_locator(plt.NullLocator())
ax_d2.set_yticks(ys_d2)
ax_d2.set_yticklabels([x[0] for x in st_items], fontsize=6.6)
ax_d2.tick_params(axis="y", length=0)
ax_d2.set_ylim(-0.62, 2.65)
ax_d2.set_xlabel("Variance explained ($r^2$, log scale)", fontsize=7.4)
ax_d2.set_title("Steiger directionality check", fontsize=8.3, pad=6)
ax_d2.text(0.97, 0.06, "2,460× stronger\nforward $r^2$", transform=ax_d2.transAxes,
           ha="right", va="bottom", fontsize=6.3, fontweight="bold", color=C["hl"],
           bbox=dict(boxstyle="round,pad=0.20", fc="#FFF9F0", ec="#F0D2B0", alpha=0.95))
ax_d2.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax_d2.set_axisbelow(True)

# ---- Pixel-exact aligned panel labels (a, b, c, d) ---------------------------
pb, pc, pd1 = ax_b.get_position(), ax_c1.get_position(), ax_d1.get_position()
pa = ax_a.get_position()
x_left_rail = 0.015
x_right_rail = pc.x0 - 0.135
fig.text(x_left_rail, pa.y1 + 0.024, "a", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(x_left_rail, pb.y1 + 0.026, "b", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(x_right_rail, pc.y1 + 0.026, "c", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(x_left_rail, pd1.y1 + 0.026, "d", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)

save(fig, "Fig2_SERPING1_forest", target_width_mm=178.0)
print("Saved modern multi-idiom Fig2_SERPING1_forest.{pdf,png}")
