#!/usr/bin/env python3
"""Fig11 trans-ancestry attenuation: SERPING1 -> CRC effect decays as European
ancestry share rises (BBJ EAS-only 1.101 -> BBJ+UKB+FinnGen 1.047 -> 31-GWAS
trans-ancestry IVW 1.016, null).

All statistics are read from disk at runtime and printed:
  - serping1_multiv_repro.tsv        BBJ per-IV Wald (lead = primary estimate)
  - meta_mr_results.tsv            BBJ+UKB+FinnGen lead-IV Wald (SERPING1 row)
  - serping1_transancestry_sensitivity.tsv  per-IV Wald vs GCST90129505 -> IVW
  - logs/transancestry_sensitivity.log      6 candidate instruments, 4/6 hit;
                                            BBJ 8,305 cases (对照 line)
  - logs/serping1_multiv_repro.log          BBJ 3/6 match
  - 04_Manuscript/Submission_IJC.tex        14,886 cases; 254,791 / 69,175 /
                                            185,616; 73% European; CKB n=3,965
The European share of the BBJ+UKB+FinnGen meta is NOT reported in any on-disk
source (the META release has per-cohort AF columns but no per-cohort N), so the
middle point is labelled "mixed (share not reported)" -- no number invented.
Usage: python -I 03_Analysis/scripts/59_fig_transancestry.py   (from project root)
"""
import csv
import math
import os
import re
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save, fmt_p

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "03_Analysis", "data")
LOGS = os.path.join(ROOT, "03_Analysis", "logs")
TEX = os.path.join(ROOT, "04_Manuscript", "Submission_EJE.tex")
if not os.path.exists(TEX):  # 2026-12-11 audit: 稿件已改名 EJE，自动探测双文件名（同 check_tex 修复）
    TEX = os.path.join(ROOT, "04_Manuscript", "Submission_IJC.tex")
INK, GRID, NULL = C["ink"], "#ECECEC", "#B0B0B0"


def tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def z2p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


# ---- 1) BBJ lead-IV Wald (primary estimate) + per-IV table -------------------
bbj = tsv(os.path.join(DATA, "serping1_multiv_repro.tsv"))
lead = max(bbj, key=lambda r: float(r["F"]))
bbj_or, bbj_lo, bbj_hi, bbj_p = (float(lead[k]) for k in ("wald_or", "wald_lo", "wald_hi", "wald_p"))
print(f"[a] BBJ lead IV chr11:{int(lead['hg38_pos']):,} F={lead['F']}: "
      f"OR={bbj_or:.4f} ({bbj_lo:.4f}-{bbj_hi:.4f}) P={bbj_p:.3e}")

# ---- 2) BBJ+UKB+FinnGen meta, lead-IV Wald (12_meta_mr.py output) -------------
meta = [r for r in tsv(os.path.join(DATA, "meta_mr_results.tsv")) if r["gene"] == "SERPING1"][0]
b, se = float(meta["beta_mr"]), float(meta["se_mr"])
meta_or, meta_lo, meta_hi, meta_p = math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se), float(meta["pval"])
print(f"[a] BBJ+UKB+FinnGen meta lead IV: OR={meta_or:.4f} ({meta_lo:.4f}-{meta_hi:.4f}) P={meta_p:.3e}")

# ---- 3) trans-ancestry IVW from per-IV betas (same algebra as 49_) -----------
ta = tsv(os.path.join(DATA, "serping1_transancestry_sensitivity.tsv"))
ivs = []
for r in ta:
    wr = float(r["beta_meta"]) / float(r["beta_exp"])
    sw = float(r["se_meta"]) / abs(float(r["beta_exp"]))
    ivs.append((wr, sw, 1.0 / sw ** 2))
    print(f"[b] trans-ancestry IV chr11:{int(r['hg38_pos']):,} F={r['F']}: "
          f"Wald OR={float(r['wald_or']):.4f} ({float(r['wald_lo']):.4f}-{float(r['wald_hi']):.4f}) "
          f"P={float(r['wald_p']):.3e}")
W = sum(w for _, _, w in ivs)
bt = sum(w * wr for wr, _, w in ivs) / W
st = math.sqrt(1.0 / W)
ta_or, ta_lo, ta_hi, ta_p = math.exp(bt), math.exp(bt - 1.96 * st), math.exp(bt + 1.96 * st), z2p(bt / st)
print(f"[a] trans-ancestry IVW ({len(ivs)} IV): OR={ta_or:.4f} ({ta_lo:.4f}-{ta_hi:.4f}) P={ta_p:.4f}")

# ---- 4) instrument coverage: 6 candidates, parse from the archived logs ------
tlog = open(os.path.join(LOGS, "transancestry_sensitivity.log"), encoding="utf-8").read()
cands = []  # (hg38_pos, F_or_None, hit_in_meta)
for m in re.finditer(r"(?:\[缺失\] )?chr11:([\d,]+)(?: [ACGT]/[ACGT] F=(\d+) Wald_OR)?", tlog):
    pos = int(m.group(1).replace(",", ""))
    if pos in [p for p, _, _ in cands]:
        continue
    cands.append((pos, float(m.group(2)) if m.group(2) else None, m.group(2) is not None))
cands.sort()
print(f"[b] candidate instruments ({len(cands)}): {[(p, f, hit) for p, f, hit in cands]}")
mlog = open(os.path.join(LOGS, "serping1_multiv_repro.log"), encoding="utf-8").read()
bbj_match = re.search(r"BBJ 匹配: (\d+)/(\d+)", mlog)
n_bbj_match, n_cand = int(bbj_match.group(1)), int(bbj_match.group(2))
bbj_cases = int(re.search(r"BBJ 东亚 ([\d,]+) 例", tlog).group(1).replace(",", ""))
print(f"[c] BBJ matched {n_bbj_match}/{n_cand}; BBJ cases={bbj_cases:,}")

# ---- 5) cohort composition from the manuscript (on disk) ---------------------
tex = open(TEX, encoding="utf-8").read()
meta_cases = int(re.search(r"BioBank Japan \+ UK Biobank \+ FinnGen, ([\d,]+) cases", tex).group(1).replace(",", ""))
m = re.search(r"([\d,]+) participants; ([\d,]+) East Asian and ([\d,]+) European", tex)
assert m, "trans-ancestry composition string not found in tex"
ta_n, ta_eas, ta_eur = (int(g.replace(",", "")) for g in m.groups())
eur_pct = 100.0 * ta_eur / ta_n
ckb_n = int(re.search(r"CKB pQTL sample \(n = ([\d,]+)\)", tex).group(1).replace(",", ""))
print(f"[c] meta cases={meta_cases:,}; trans-ancestry N={ta_n:,} (EAS {ta_eas:,} + EUR {ta_eur:,}); "
      f"European share={eur_pct:.1f}%; CKB pQTL n={ckb_n:,}")

# ============================ figure =========================================
fig = plt.figure(figsize=(6.8, 7.5))
gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.85], hspace=0.30)
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[1, 0])
ax_c = fig.add_axes([0.03, 0.05, 0.94, 0.24])


def forest(ax, rows, xlim, xticks, xlabel, title):
    """rows: (label, or, lo, hi, p, color_key, annotation_lines)"""
    y = np.arange(len(rows))[::-1]
    for i, (lab, o, lo, hi, p, key, ann) in enumerate(rows):
        col = C[key]
        ax.errorbar(o, y[i], xerr=[[o - lo], [hi - o]], fmt="o", color=col, ecolor=col,
                    elinewidth=1.1, ms=6, capsize=3, mec="white", mew=0.6, zorder=3)
        ax.text(0.99, y[i], ann, va="center", ha="right", fontsize=8, color=INK,
                transform=ax.get_yaxis_transform(), linespacing=1.5)
    ax.plot([r[1] for r in rows], y, color=INK, lw=0.8, alpha=0.35, zorder=2)
    ax.axvline(1.0, color=NULL, lw=0.9, ls="--", zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(t) for t in xticks], fontsize=8)
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(xlabel)
    ax.set_title(title, fontsize=8.5)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)


def stars(p):
    return "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else ""


rows_a = [
    ("BBJ only — East Asian\n(lead IV)", bbj_or, bbj_lo, bbj_hi, bbj_p,
     "risk" if bbj_p < 0.05 else "neutral",
     f"{bbj_or:.3f} ({bbj_lo:.3f}–{bbj_hi:.3f}){stars(bbj_p)}\n"
     f"{fmt_p(bbj_p)} · {bbj_cases:,} cases · 0% European"),
    ("BBJ + UKB + FinnGen\nmeta (lead IV)", meta_or, meta_lo, meta_hi, meta_p,
     "risk" if meta_p < 0.05 else "neutral",
     f"{meta_or:.3f} ({meta_lo:.3f}–{meta_hi:.3f}){stars(meta_p)}\n"
     f"{fmt_p(meta_p)} · {meta_cases:,} cases · mixed"),
    (f"Trans-ancestry meta\n31 GWAS (IVW, {len(ivs)} IVs)", ta_or, ta_lo, ta_hi, ta_p,
     "risk" if ta_p < 0.05 else "neutral",
     f"{ta_or:.3f} ({ta_lo:.3f}–{ta_hi:.3f}){stars(ta_p)}\n"
     f"{fmt_p(ta_p)} · {ta_n:,} people · {eur_pct:.0f}% European"),
]
print("[a] row colors:", [(r[0].split(' (')[0], r[5]) for r in rows_a])
forest(ax_a, rows_a, (0.88, 1.55), [0.9, 1.0, 1.1, 1.2, 1.4],
       "Odds ratio per SD SERPING1 (log scale)",
       "Stepwise attenuation, ordered by European share")
ax_a.text(0.01, 0.97, "European share: 0% → mixed → 73%", transform=ax_a.transAxes,
          fontsize=8, color=INK, va="top", ha="left", style="italic")
panel_label(ax_a, "a")

# ---- (b) per-instrument coverage: 6 candidates x {BBJ, trans-ancestry} -------
bbj_by_pos = {int(r["hg38_pos"]): r for r in bbj}
ta_by_pos = {int(r["hg38_pos"]): r for r in ta}
ybase = np.arange(len(cands))[::-1]
COL_BBJ, COL_TA = C["protect"], C["hl"]
for i, (pos, f, hit) in enumerate(cands):
    for dy, src, col, tag in ((0.17, bbj_by_pos, COL_BBJ, "BBJ"),
                              (-0.17, ta_by_pos, COL_TA, "meta")):
        r = src.get(pos)
        if r is None:
            ax_b.text(0.715, ybase[i] + dy, "absent", fontsize=8, color=C["neutral"],
                      va="center", ha="left")
            continue
        o, lo, hi = float(r["wald_or"]), float(r["wald_lo"]), float(r["wald_hi"])
        ax_b.errorbar(o, ybase[i] + dy, xerr=[[o - lo], [hi - o]], fmt="o", color=col,
                      ecolor=col, elinewidth=1.0, ms=4.5, capsize=2.5, mec="white",
                      mew=0.5, zorder=3)
        print(f"[b] {tag} chr11:{pos:,}: OR={o:.4f} ({lo:.4f}-{hi:.4f})")
labels = []
for pos, f, hit in cands:
    lab = f"chr11:{pos / 1e6:.2f} Mb"
    if f is not None:
        lab += f" (F={f:.0f})"
    labels.append(lab)
ax_b.set_yticks(ybase)
ax_b.set_yticklabels(labels, fontsize=8)
ax_b.axvline(1.0, color=NULL, lw=0.9, ls="--", zorder=1)
ax_b.set_xscale("log")
ax_b.set_xlim(0.7, 1.42)
ax_b.set_xticks([0.75, 0.85, 1.0, 1.15, 1.3])
ax_b.set_xticklabels(["0.75", "0.85", "1.0", "1.15", "1.3"], fontsize=8)
ax_b.xaxis.set_minor_formatter(NullFormatter())
ax_b.set_ylim(-0.6, len(cands) - 0.4)
ax_b.set_xlabel("Wald OR per instrument (log scale)")
ax_b.set_title(f"Instrument coverage (GRCh38): {n_bbj_match}/{n_cand} in BBJ, {len(ta)}/{n_cand} in trans-ancestry meta",
               fontsize=8.5)
ax_b.tick_params(axis="y", length=0)
ax_b.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax_b.set_axisbelow(True)
h = [plt.Line2D([], [], color=COL_BBJ, marker="o", ls="", ms=4.5, label=f"BBJ (EAS, {n_bbj_match} IVs)"),
     plt.Line2D([], [], color=COL_TA, marker="o", ls="", ms=4.5, label=f"Trans-ancestry ({len(ta)} IVs)")]
ax_b.legend(handles=h, loc="upper right", frameon=False, fontsize=8)
panel_label(ax_b, "b")

# ---- (c) power caveat table --------------------------------------------------
ax_c.axis("off")
ax_c.set_xticks([])
ax_c.set_yticks([])
panel_label(ax_c, "c", x=-0.01, y=1.05)
tab = [
    ["Resource", "Sample", "European\nshare", "Instruments"],
    ["BBJ only\n(East Asian)", f"{bbj_cases:,} cases", "0% (EAS only)", f"lead IV\n({n_bbj_match}/{n_cand} matched)"],
    ["BBJ + UKB\n+ FinnGen", f"{meta_cases:,} cases", "mixed (share\nnot reported)", "lead IV"],
    ["Trans-ancestry\n(31 GWAS)", f"{ta_n:,} people\n({ta_eas:,} EAS + {ta_eur:,} EUR)", f"{eur_pct:.0f}%", f"IVW\n({len(ta)}/{n_cand} matched)"],
]
xs = [0.0, 0.20, 0.52, 0.72]
for j, row in enumerate(tab):
    yy = 0.90 - j * 0.18
    for k, cell in enumerate(row):
        ax_c.text(xs[k], yy, cell, fontsize=8, color=INK,
                  fontweight="bold" if j == 0 else "normal", va="center", ha="left",
                  transform=ax_c.transAxes, linespacing=1.35)
    if j == 0:
        ax_c.plot([0, 0.98], [yy - 0.09, yy - 0.09], color=GRID, lw=0.8, transform=ax_c.transAxes)
ax_c.text(0.0, 0.06,
          f"Exposure: CKB plasma pQTL, n={ckb_n:,} (East Asian). The larger East Asian-only\n"
          "CRC GWAS (GCST009869; 23,572 cases) deposits P-values only (no signed\n"
          "effect size) and shows no locus signal (Fig. 4); gradient is indirect.",
          fontsize=8, color=INK, va="center", ha="left", style="italic",
          transform=ax_c.transAxes, linespacing=1.5)

fig.suptitle("SERPING1 → CRC: effect attenuation with rising European ancestry share", fontsize=10, y=0.99)
fig.subplots_adjust(left=0.28, right=0.97, top=0.88, bottom=0.34, wspace=0.30, hspace=0.30)
save(fig, "Fig11_transancestry_attenuation")

# ---- color verification by pixel counting (not by eye) -----------------------
from PIL import Image
im = np.asarray(Image.open(os.path.join(ROOT, "03_Analysis", "figures",
                                        "Fig11_transancestry_attenuation.png")).convert("RGB"))
for name in ("risk", "protect", "hl", "neutral"):
    tgt = np.array([int(C[name][i:i + 2], 16) for i in (1, 3, 5)])
    n = int((np.abs(im.astype(int) - tgt).max(axis=2) <= 12).sum())
    print(f"[color] {name} {C[name]}: {n} pixels")
