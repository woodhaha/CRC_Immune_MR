#!/usr/bin/env python3
"""Figure S1 (Fig11) trans-ancestry sensitivity & rs4926-A deconvolution:
  (a) Stepwise pQTL MR attenuation as European ancestry share increases
      (BBJ EAS-only 1.101 -> BBJ+UKB+FinnGen 1.047 -> 31-GWAS IVW 1.016).
  (b) Per-instrument GRCh38 coverage matrix (BBJ 3/6 vs Meta 4/6) and F-scaled
      Wald OR shifts across all 6 candidate cis-pQTLs.
  (c) Per-allele rs4926-A (V480M) IVW ancestry deconvolution & Cochran Q
      heterogeneity paired with outcome cohort ancestry composition and the
      GCST009869 P-only caveat.

All statistics are read dynamically from disk at runtime and logged:
  - serping1_multiv_repro.tsv             BBJ per-IV Wald (lead = primary)
  - meta_mr_results.tsv                   BBJ+UKB+FinnGen lead-IV Wald
  - serping1_transancestry_sensitivity.tsv  per-IV Wald vs GCST90129505 -> IVW
  - eur_and_deconvolved_eas_mr.tsv        per-allele rs4926-A & Cochran Q tests
  - logs/transancestry_sensitivity.log    6 candidate instruments, 4/6 hit
  - logs/serping1_multiv_repro.log        BBJ 3/6 match
  - 04_Manuscript/Submission_JPR.tex      sample counts & European share

Usage: python -I 03_Analysis/scripts/59_fig_transancestry.py   (from project root)
"""
import csv
import math
import os
import re
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.ticker import NullFormatter

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, save, fmt_p

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "03_Analysis", "data")
LOGS = os.path.join(ROOT, "03_Analysis", "logs")
TEX = os.path.join(ROOT, "04_Manuscript", "Submission_JPR.tex")
if not os.path.exists(TEX):
    TEX = os.path.join(ROOT, "04_Manuscript", "Submission_IJC.tex")

INK = C["ink"]
MUTED = "#5A626E"
GRID = "#E9EDF2"
NULL_COL = "#9AA3AE"
STRIPE = "#F6F8FB"
LEAD_BG = "#FFF7EB"


def tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def z2p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def stars(p):
    return "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def fmt_p_short(p):
    if p >= 0.01:
        return f"$P = {p:.3f}$" if p < 0.1 else f"$P = {p:.2f}$"
    e = int(math.floor(math.log10(p)))
    m = p / 10.0 ** e
    return f"$P = {m:.2g} \\times 10^{{{e}}}$"


# ---- 1) BBJ lead-IV Wald (primary estimate) + per-IV table -------------------
bbj = tsv(os.path.join(DATA, "serping1_multiv_repro.tsv"))
lead = max(bbj, key=lambda r: float(r["F"]))
lead_pos = int(lead["hg38_pos"])
bbj_or, bbj_lo, bbj_hi, bbj_p = (float(lead[k]) for k in ("wald_or", "wald_lo", "wald_hi", "wald_p"))
print(f"[a] BBJ lead IV chr11:{lead_pos:,} F={lead['F']}: "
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
attenuation_pct = 100.0 * (1.0 - math.log(ta_or) / math.log(bbj_or))
print(f"[a] trans-ancestry IVW ({len(ivs)} IV): OR={ta_or:.4f} ({ta_lo:.4f}-{ta_hi:.4f}) "
      f"P={ta_p:.4f} (log-OR attenuation={attenuation_pct:.1f}%)")

# ---- 4) instrument coverage: 6 candidates, parse from archived logs ----------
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

# ---- 5) cohort composition from manuscript -----------------------------------
tex = open(TEX, encoding="utf-8").read()
m_meta = re.search(r"(?:BioBank Japan|BBJ) \+ UK Biobank \+ FinnGen(?: CRC meta-analysis)?[,\s\(]+([\d,]+) cases", tex)
assert m_meta, "BBJ+UKB+FinnGen case count not found in tex"
meta_cases = int(m_meta.group(1).replace(",", ""))
m = re.search(r"([\d,]+) participants[:;] ([\d,]+) East Asian and ([\d,]+) European", tex)
assert m, "trans-ancestry composition string not found in tex"
ta_n, ta_eas, ta_eur = (int(g.replace(",", "")) for g in m.groups())
eur_pct = 100.0 * ta_eur / ta_n
eas_pct = 100.0 * ta_eas / ta_n
m_ckb = re.search(r"CKB pQTL sample \(n = ([\d,]+)\)|in ([\d,]+) Chinese adults", tex)
assert m_ckb, "CKB sample size not found in tex"
ckb_n = int((m_ckb.group(1) or m_ckb.group(2)).replace(",", ""))
print(f"[c] meta cases={meta_cases:,}; trans-ancestry N={ta_n:,} (EAS {ta_eas:,} + EUR {ta_eur:,}); "
      f"European share={eur_pct:.1f}%; CKB pQTL n={ckb_n:,}")

# ---- 6) per-allele rs4926-A IVW deconvolution & heterogeneity ----------------
deconv_rows = tsv(os.path.join(DATA, "eur_and_deconvolved_eas_mr.tsv"))
pa_map = {r["outcome"]: r for r in deconv_rows if r["analysis"] == "per_allele"}
het_map = {r["outcome"]: r for r in deconv_rows if r["analysis"] == "heterogeneity"}
q_bbj_eur = float(het_map["BBJ_vs_EUR"]["OR"].replace("Q=", ""))
p_bbj_eur = float(het_map["BBJ_vs_EUR"]["P"])
q_eas_eur = float(het_map["EAS_deconv_vs_EUR"]["OR"].replace("Q=", ""))
p_eas_eur = float(het_map["EAS_deconv_vs_EUR"]["P"])
print(f"[c] rs4926-A het BBJ vs EUR: Q={q_bbj_eur:.2f} P={p_bbj_eur:.3e}; "
      f"Deconv EAS vs EUR: Q={q_eas_eur:.2f} P={p_eas_eur:.4f}")


# ============================ figure =========================================
fig = plt.figure(figsize=(7.05, 8.20), facecolor="white")

# Exact pixel-aligned axes coordinates (left rail x=0.238 across all 3 panels)
ax_a = fig.add_axes([0.238, 0.716, 0.737, 0.214])
ax_cov = fig.add_axes([0.238, 0.378, 0.068, 0.252])
ax_b = fig.add_axes([0.314, 0.378, 0.661, 0.252])
ax_c1 = fig.add_axes([0.238, 0.058, 0.382, 0.232])
ax_c2 = fig.add_axes([0.656, 0.168, 0.319, 0.122])
ax_note = fig.add_axes([0.656, 0.018, 0.319, 0.116])

# Left-rail aligned panel letters a, b, c
for letter, yfig in (("a", 0.982), ("b", 0.680), ("c", 0.320)):
    fig.text(0.014, yfig, letter, fontsize=11, fontweight="bold",
             va="top", ha="left", color=INK)

# ==============================================================================
# Panel (a): Stepwise pQTL MR attenuation ordered by European share
# ==============================================================================
rows_a = [
    ("BBJ only (East Asian)\nlead IV", bbj_or, bbj_lo, bbj_hi, bbj_p,
     "risk", "0% EUR", "#FDECEB", C["risk"],
     f"{bbj_or:.3f} ({bbj_lo:.3f}–{bbj_hi:.3f}){stars(bbj_p)}\n"
     f"{fmt_p(bbj_p)} · {bbj_cases:,} cases"),
    ("BBJ + UKB + FinnGen\nmeta (lead IV)", meta_or, meta_lo, meta_hi, meta_p,
     "hl", "mixed", "#FEF3E2", "#B8650A",
     f"{meta_or:.3f} ({meta_lo:.3f}–{meta_hi:.3f}){stars(meta_p)}\n"
     f"{fmt_p(meta_p)} · {meta_cases:,} cases"),
    (f"Trans-ancestry 31 GWAS\nIVW ({len(ivs)}/6 IVs)", ta_or, ta_lo, ta_hi, ta_p,
     "neutral", f"{eur_pct:.0f}% EUR", "#EEF1F5", MUTED,
     f"{ta_or:.3f} ({ta_lo:.3f}–{ta_hi:.3f})\n"
     f"{fmt_p(ta_p)} · {ta_n:,} people"),
]
print("[a] row colors:", [(r[0].split("\n")[0], r[5]) for r in rows_a])

ya = np.array([2.0, 1.0, 0.0])
ors_a = np.array([r[1] for r in rows_a])

# Shaded alternating bands & soft decay wedge toward OR = 1.0
for i in range(len(rows_a)):
    if i % 2 == 0:
        ax_a.axhspan(ya[i] - 0.44, ya[i] + 0.44, color=STRIPE, lw=0, zorder=0)
ax_a.fill_betweenx(ya, 1.0, ors_a, color=C["risk"], alpha=0.075, zorder=1)
ax_a.plot(ors_a, ya, color=C["risk"], lw=1.15, ls="-", alpha=0.45, zorder=2)
ax_a.axvline(1.0, color=NULL_COL, lw=1.0, ls="--", zorder=1)

for i, (lab, o, lo, hi, p, key, pill_txt, pill_bg, pill_fg, ann) in enumerate(rows_a):
    col = C[key]
    mk = "D" if i == 0 else "o"
    ms = 6.2 if i == 0 else 6.4
    ax_a.errorbar(o, ya[i], xerr=[[o - lo], [hi - o]], fmt=mk, color=col, ecolor=col,
                  elinewidth=1.6, ms=ms, capsize=2.8, capthick=1.1,
                  mec="white", mew=0.75, zorder=4)
    # Ancestry share pill (centered at x_axes=0.565)
    ax_a.text(0.565, ya[i], pill_txt, va="center", ha="center",
              fontsize=6.9, fontweight="bold", color=pill_fg,
              transform=ax_a.get_yaxis_transform(),
              bbox=dict(boxstyle="round,pad=0.26,rounding_size=0.35",
                        fc=pill_bg, ec=pill_fg, lw=0.55, alpha=0.95),
              zorder=5)
    # Right-aligned 2-line statistics
    ax_a.text(0.988, ya[i], ann, va="center", ha="right",
              fontsize=7.3, color=INK, transform=ax_a.get_yaxis_transform(),
              linespacing=1.36, zorder=5)

ax_a.set_yticks(ya)
ax_a.set_yticklabels([r[0] for r in rows_a], fontsize=7.6, color=INK)
ax_a.set_xscale("log")
ax_a.set_xlim(0.92, 1.56)
ax_a.set_xticks([0.95, 1.0, 1.05, 1.10, 1.15, 1.20])
ax_a.set_xticklabels(["0.95", "1.00", "1.05", "1.10", "1.15", "1.20"], fontsize=7.4)
ax_a.xaxis.set_minor_locator(plt.NullLocator())
ax_a.xaxis.set_minor_formatter(NullFormatter())
ax_a.set_ylim(-0.56, 2.56)
ax_a.set_xlabel("Odds ratio per SD SERPING1 (log scale)", fontsize=7.9, labelpad=3)
ax_a.set_title(
    f"Stepwise MR attenuation across European ancestry share (−{attenuation_pct:.0f}% log-OR)",
    fontsize=8.5, loc="left", pad=16, color=INK,
)
# Subtle column header labels cleanly below panel title
ax_a.text(0.565, 1.015, "EUR share", transform=ax_a.transAxes, fontsize=6.7,
          color=MUTED, fontweight="bold", ha="center", va="bottom")
ax_a.text(0.988, 1.015, "OR (95% CI) / P · sample", transform=ax_a.transAxes, fontsize=6.7,
          color=MUTED, fontweight="bold", ha="right", va="bottom")
ax_a.tick_params(axis="y", length=0, pad=5)
ax_a.grid(axis="x", color=GRID, lw=0.55, zorder=0)
ax_a.set_axisbelow(True)

# ==============================================================================
# Panel (b): 2-column coverage matrix + F-scaled per-instrument Wald OR forest
# ==============================================================================
bbj_by_pos = {int(r["hg38_pos"]): r for r in bbj}
ta_by_pos = {int(r["hg38_pos"]): r for r in ta}
yb = np.arange(len(cands), dtype=float)[::-1]
COL_BBJ, COL_TA = C["protect"], C["hl"]

# Coverage strip axis formatting
ax_cov.set_xlim(-0.6, 1.6)
ax_cov.set_ylim(-0.58, len(cands) - 0.42)
ax_cov.set_xticks([0, 1])
ax_cov.set_xticklabels(["", ""])
ax_cov.tick_params(axis="both", length=0, pad=5)
for sp in ("top", "right", "bottom", "left"):
    ax_cov.spines[sp].set_visible(False)
ax_cov.text(0, 1.015, "BBJ", ha="center", va="bottom",
            fontsize=6.7, fontweight="bold", color=COL_BBJ,
            transform=ax_cov.get_xaxis_transform())
ax_cov.text(1, 1.015, "Meta", ha="center", va="bottom",
            fontsize=6.7, fontweight="bold", color=COL_TA,
            transform=ax_cov.get_xaxis_transform())

labels_b = []
for i, (pos, f_val, hit) in enumerate(cands):
    y_i = yb[i]
    is_lead = (pos == lead_pos)
    r_bbj = bbj_by_pos.get(pos)
    r_ta = ta_by_pos.get(pos)
    bg = LEAD_BG if is_lead else (STRIPE if i % 2 == 0 else None)
    if bg is not None:
        ax_cov.axhspan(y_i - 0.45, y_i + 0.45, color=bg, lw=0, zorder=0)
        ax_b.axhspan(y_i - 0.45, y_i + 0.45, color=bg, lw=0, zorder=0)
    if is_lead:
        ax_b.axhline(y_i - 0.45, color="#F0C98D", lw=0.6, zorder=1)
        ax_b.axhline(y_i + 0.45, color="#F0C98D", lw=0.6, zorder=1)
        ax_cov.axhline(y_i - 0.45, color="#F0C98D", lw=0.6, zorder=1)
        ax_cov.axhline(y_i + 0.45, color="#F0C98D", lw=0.6, zorder=1)

    # Presence dots in ax_cov
    for xcol, r_cur, col in ((0, r_bbj, COL_BBJ), (1, r_ta, COL_TA)):
        if r_cur is not None:
            ax_cov.plot(xcol, y_i, marker="o", ms=5.8, color=col,
                        mec="white", mew=0.6, zorder=3)
        else:
            ax_cov.plot(xcol, y_i, marker="o", ms=5.0, color="white",
                        mec=C["neutral"], mew=0.9, zorder=3)

    # Label string
    lab = f"chr11:{pos / 1e6:.2f} Mb"
    if f_val is not None:
        lab += f"  (F={f_val:,.0f})"
    labels_b.append((lab, is_lead, r_bbj is None and r_ta is None))

    # Forest plotting in ax_b
    if r_bbj is None and r_ta is None:
        ax_b.plot([0.75, 1.30], [y_i, y_i], color="#D6DCE3", lw=0.75, ls=":", zorder=1)
        ax_b.text(1.0, y_i, "absent in both GWAS", fontsize=6.9, color=MUTED,
                  style="italic", va="center", ha="center",
                  bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#DFE4EA", lw=0.5),
                  zorder=3)
        continue

    ms_f = 4.6 + 1.35 * max(0.0, math.log10(f_val) - 1.75) if f_val else 4.8
    # Connector between BBJ and Meta point estimates if both present
    if r_bbj is not None and r_ta is not None:
        o1, o2 = float(r_bbj["wald_or"]), float(r_ta["wald_or"])
        ax_b.plot([o1, o2], [y_i + 0.16, y_i - 0.16], color="#7A8491",
                  lw=0.95, alpha=0.65, zorder=2)

    for dy, r_cur, col, tag in ((0.16, r_bbj, COL_BBJ, "BBJ"),
                                (-0.16, r_ta, COL_TA, "meta")):
        if r_cur is None:
            continue
        o, lo, hi = float(r_cur["wald_or"]), float(r_cur["wald_lo"]), float(r_cur["wald_hi"])
        ax_b.errorbar(o, y_i + dy, xerr=[[o - lo], [hi - o]], fmt="o", color=col,
                      ecolor=col, elinewidth=1.35 if is_lead else 1.15,
                      ms=ms_f, capsize=2.4, capthick=0.95,
                      mec="white", mew=0.6, zorder=4)
        print(f"[b] {tag} chr11:{pos:,}: OR={o:.4f} ({lo:.4f}-{hi:.4f})")

    # Right-aligned compact shift summary
    if r_bbj is not None and r_ta is not None:
        o1, o2 = float(r_bbj["wald_or"]), float(r_ta["wald_or"])
        txt = f"{o1:.3f} → {o2:.3f}" + (" (lead)" if is_lead else "")
        ax_b.text(0.988, y_i, txt, va="center", ha="right",
                  fontsize=7.2, fontweight="bold" if is_lead else "normal",
                  color=INK if is_lead else MUTED,
                  transform=ax_b.get_yaxis_transform(), zorder=5)
    elif r_ta is not None:
        o2 = float(r_ta["wald_or"])
        ax_b.text(0.988, y_i, f"absent → {o2:.3f}", va="center", ha="right",
                  fontsize=7.1, color=MUTED, style="italic",
                  transform=ax_b.get_yaxis_transform(), zorder=5)

ax_cov.set_yticks(yb)
ax_cov.set_yticklabels([x[0] for x in labels_b], fontsize=7.4)
for tick, (_, is_lead, is_abs) in zip(ax_cov.get_yticklabels(), labels_b):
    if is_lead:
        tick.set_fontweight("bold")
        tick.set_color(INK)
    elif is_abs:
        tick.set_color(C["neutral"])
    else:
        tick.set_color(INK)

ax_b.axvline(1.0, color=NULL_COL, lw=1.0, ls="--", zorder=1)
ax_b.set_xscale("log")
ax_b.set_xlim(0.73, 1.64)
ax_b.set_xticks([0.75, 0.85, 1.0, 1.15, 1.30])
ax_b.set_xticklabels(["0.75", "0.85", "1.00", "1.15", "1.30"], fontsize=7.4)
ax_b.xaxis.set_minor_locator(plt.NullLocator())
ax_b.xaxis.set_minor_formatter(NullFormatter())
ax_b.set_ylim(-0.58, len(cands) - 0.42)
ax_b.set_yticks([])
ax_b.spines["left"].set_visible(False)
ax_b.set_xlabel(r"Wald OR per instrument (log scale; marker size $\propto \log_{10} F$)", fontsize=7.9, labelpad=3)
ax_cov.set_title(
    f"Instrument coverage (GRCh38): {n_bbj_match}/{n_cand} in BBJ, {len(ta)}/{n_cand} in trans-ancestry meta",
    fontsize=8.5, loc="left", pad=16, color=INK,
)
ax_b.text(0.988, 1.015, "BBJ → Meta OR", transform=ax_b.transAxes, fontsize=6.7,
          color=MUTED, fontweight="bold", ha="right", va="bottom")
ax_b.grid(axis="x", color=GRID, lw=0.55, zorder=0)
ax_b.set_axisbelow(True)

# Clean compact legend in upper-right (over row 0 which is absent in both)
h_b = [
    plt.Line2D([], [], color=COL_BBJ, marker="o", ls="", ms=5.2, label=f"BBJ EAS ({n_bbj_match}/{n_cand})"),
    plt.Line2D([], [], color=COL_TA, marker="o", ls="", ms=5.2, label=f"Trans-ancestry ({len(ta)}/{n_cand})"),
]
ax_b.legend(handles=h_b, loc="upper right", bbox_to_anchor=(0.995, 0.995),
            frameon=True, facecolor="white", edgecolor="#DFE4EA",
            framealpha=0.96, fontsize=6.9, handletextpad=0.35, borderpad=0.32, labelspacing=0.25)

# ==============================================================================
# Panel (c) Left: Per-allele rs4926-A (V480M) ancestry deconvolution forest
# ==============================================================================
pa_order = [
    ("BBJ_8305cases", "BBJ discovery\n(8,305 EAS cases)", "risk", "D"),
    ("EAS_deconv_21731cases", "IVW-deconvolved EAS\n(21,731 cases, incl. BBJ)", "protect", "o"),
    ("TransAncestry_100204cases", "Trans-ancestry meta\n(100,204 cases)", "hl", "o"),
    ("EUR_78473cases", "Pure European\n(78,473 EUR cases)", "neutral", "o"),
]
yc = np.arange(len(pa_order), dtype=float)[::-1]

for i, (key_out, lab, ckey, mk) in enumerate(pa_order):
    r = pa_map[key_out]
    o, lo, hi, p = float(r["OR"]), float(r["CI_lo"]), float(r["CI_hi"]), float(r["P"])
    col = C[ckey]
    if i % 2 == 0:
        ax_c1.axhspan(yc[i] - 0.44, yc[i] + 0.44, color=STRIPE, lw=0, zorder=0)
    ax_c1.errorbar(o, yc[i], xerr=[[o - lo], [hi - o]], fmt=mk, color=col, ecolor=col,
                   elinewidth=1.45, ms=5.8, capsize=2.5, capthick=1.0,
                   mec="white", mew=0.65, zorder=4)
    txt = f"{o:.3f}{stars(p)}\n{fmt_p_short(p)}"
    ax_c1.text(0.985, yc[i], txt, va="center", ha="right", fontsize=6.9,
               color=INK if i == 0 else MUTED, fontweight="bold" if i == 0 else "normal",
               transform=ax_c1.get_yaxis_transform(), linespacing=1.22, zorder=5)
    print(f"[c] per-allele {key_out}: OR={o:.4f} ({lo:.4f}-{hi:.4f}) P={p:.4g}")

ax_c1.axvline(1.0, color=NULL_COL, lw=1.0, ls="--", zorder=1)
ax_c1.set_yticks(yc)
ax_c1.set_yticklabels([x[1] for x in pa_order], fontsize=7.2, color=INK)
ax_c1.set_xscale("log")
ax_c1.set_xlim(0.955, 1.34)
ax_c1.set_xticks([0.96, 1.0, 1.05, 1.10, 1.15, 1.20])
ax_c1.set_xticklabels(["0.96", "1.00", "1.05", "1.10", "1.15", "1.20"], fontsize=7.1)
ax_c1.xaxis.set_minor_locator(plt.NullLocator())
ax_c1.xaxis.set_minor_formatter(NullFormatter())
ax_c1.set_ylim(-0.56, len(pa_order) - 0.44)
ax_c1.set_xlabel("Per-allele rs4926-A OR (log scale)", fontsize=7.7, labelpad=3)
ax_c1.set_title("Per-allele rs4926-A (V480M) deconvolution", fontsize=8.3, loc="left", pad=7, color=INK)
ax_c1.tick_params(axis="y", length=0, pad=4)
ax_c1.grid(axis="x", color=GRID, lw=0.55, zorder=0)
ax_c1.set_axisbelow(True)

# ==============================================================================
# Panel (c) Right Top: Outcome cohort ancestry composition stacked bars
# ==============================================================================
comp_rows = [
    (f"BBJ ({bbj_cases:,} cases)", 100.0, 0.0, False, "100% EAS"),
    (f"BBJ + UKB + FG ({meta_cases:,} cases)", 0.0, 0.0, True, "mixed (share not reported)"),
    (f"31-GWAS meta ({ta_n:,} people)", eas_pct, eur_pct, False, None),
    ("Pure EUR GCST90255675 (78,473 cases)", 0.0, 100.0, False, "100% EUR"),
]
y2 = np.arange(len(comp_rows), dtype=float)[::-1]
bar_h = 0.44

for i, (title_txt, p_eas, p_eur, is_mixed, center_lbl) in enumerate(comp_rows):
    yi = y2[i]
    # Inline micro-label above each bar
    ax_c2.text(0.0, yi + 0.27, title_txt, ha="left", va="bottom",
               fontsize=6.35, color=INK, fontweight="bold" if i == 2 else "normal")
    if is_mixed:
        ax_c2.barh(yi, 100.0, height=bar_h, color="#E7ECF2", edgecolor="#B7C1CE",
                   hatch="////", lw=0.6, zorder=2)
        ax_c2.text(50.0, yi, center_lbl, ha="center", va="center",
                   fontsize=6.2, color=INK, style="italic",
                   bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.84),
                   zorder=4)
    else:
        if p_eas > 0:
            ax_c2.barh(yi, p_eas, height=bar_h, color=C["protect"], edgecolor="white", lw=0.5, zorder=2)
        if p_eur > 0:
            ax_c2.barh(yi, p_eur, left=p_eas, height=bar_h,
                       color=C["hl"] if p_eas > 0 else "#C99652",
                       edgecolor="white", lw=0.5, zorder=2)
        if center_lbl:
            ax_c2.text(50.0, yi, center_lbl, ha="center", va="center",
                       fontsize=6.4, color="white", fontweight="bold", zorder=4)
        else:
            ax_c2.text(p_eas / 2.0, yi, f"{p_eas:.0f}%", ha="center", va="center",
                       fontsize=6.3, color="white", fontweight="bold", zorder=4)
            ax_c2.text(p_eas + p_eur / 2.0, yi, f"{p_eur:.0f}% EUR", ha="center", va="center",
                       fontsize=6.4, color="white", fontweight="bold", zorder=4)

ax_c2.set_xlim(0, 100)
ax_c2.set_ylim(-0.42, len(comp_rows) - 0.12)
ax_c2.set_xticks([0, 50, 100])
ax_c2.set_xticklabels(["0%", "50%", "100%"], fontsize=6.7, color=MUTED)
ax_c2.set_yticks([])
ax_c2.spines["left"].set_visible(False)
ax_c2.set_title("Ancestry share (EAS vs EUR)", fontsize=8.3, loc="left", pad=7, color=INK)
ax_c2.tick_params(axis="x", length=2.0, pad=1.5)

# ==============================================================================
# Panel (c) Right Bottom: Cochran Q heterogeneity verdict + GCST009869 caveat card
# ==============================================================================
ax_note.axis("off")
ax_note.set_xlim(0, 1)
ax_note.set_ylim(0, 1)
card = FancyBboxPatch((0.005, 0.02), 0.99, 0.95,
                      boxstyle="round,pad=0.015,rounding_size=0.04",
                      facecolor="#F7F9FC", edgecolor="#D3DBE6", lw=0.75, zorder=1)
ax_note.add_patch(card)
ax_note.add_patch(Rectangle((0.005, 0.04), 0.018, 0.91, facecolor=C["protect"], edgecolor="none", zorder=2))

ax_note.text(0.055, 0.91, "Heterogeneity (Cochran Q, rs4926-A)",
             fontsize=6.45, fontweight="bold", color=INK, va="top", ha="left", zorder=3)
ax_note.text(0.055, 0.74,
             f"BBJ vs EUR: Q = {q_bbj_eur:.1f}, {fmt_p_short(p_bbj_eur)}\n"
             f"Deconv. EAS vs EUR: Q = {q_eas_eur:.2f}, {fmt_p_short(p_eas_eur)}",
             fontsize=6.2, color=INK, va="top", ha="left", linespacing=1.28, zorder=3)
ax_note.text(0.055, 0.46,
             "→ BBJ winner's curse (not ancestry-specific)",
             fontsize=6.2, fontweight="bold", color=C["protect"], va="top", ha="left", zorder=3)
ax_note.plot([0.055, 0.96], [0.33, 0.33], color="#D9E0EA", lw=0.6, zorder=3)
ax_note.text(0.055, 0.27,
             f"Caveat: GCST009869 (23,572 EAS) is P-only\n"
             f"(null, Fig. 4); CKB pQTL n = {ckb_n:,} EAS.",
             fontsize=6.05, color=MUTED, style="italic", va="top", ha="left",
             linespacing=1.24, zorder=3)

save(fig, "Fig11_transancestry_attenuation", target_width_mm=176.0)

# ---- color verification by pixel counting (not by eye) -----------------------
from PIL import Image
im = np.asarray(Image.open(os.path.join(ROOT, "03_Analysis", "figures",
                                        "Fig11_transancestry_attenuation.png")).convert("RGB"))
for name in ("risk", "protect", "hl", "neutral"):
    tgt = np.array([int(C[name][i:i + 2], 16) for i in (1, 3, 5)])
    n = int((np.abs(im.astype(int) - tgt).max(axis=2) <= 12).sum())
    print(f"[color] {name} {C[name]}: {n} pixels")
