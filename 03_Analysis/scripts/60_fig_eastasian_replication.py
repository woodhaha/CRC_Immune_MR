#!/usr/bin/env python3
"""Fig12 East Asian clinical replication of SERPING1 -- the honest, inconclusive
picture: (a) forest of Cox HR per SD for 3 East Asian cohorts vs 3 predominantly
European contrast cohorts; (b) MSI/MMR expression contrasts (EAS vs EUR);
(c) GSE71222 metastasis endpoint (no survival data -> cannot replicate survival).

Statistics reuse 47_eastasian_recheck.py's Breslow Cox solver (importing it also
re-runs and prints its archived recheck). Loaders keep t == 0 rows (zero-time
deaths ARE events: TCGA has 4, GSE39582 has 4; a t>0 filter silently drops them).
Manuscript values are parsed from Submission_JPR.tex at runtime (IJC fallback); where they
differ from the recomputation only in the 3rd decimal the manuscript value is
plotted (tie-handling/rounding), and both are printed.
Usage: python -I 03_Analysis/scripts/60_fig_eastasian_replication.py  (from root)
"""
import csv
import importlib.util
import json
import math
import os
import re
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.ticker import NullFormatter
from scipy import stats as sstats

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save, fmt_p

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "03_Analysis", "data")
TEX = os.path.join(ROOT, "04_Manuscript", "Submission_JPR.tex")
if not os.path.exists(TEX):  # 59_/check_tex 同类 bug：文件名随目标刊改名
    TEX = os.path.join(ROOT, "04_Manuscript", "Submission_IJC.tex")
INK, GRID, NULL = C["ink"], "#ECECEC", "#B0B0B0"

# ---- reuse the archived Breslow Cox solver (its import prints the recheck) ---
_spec = importlib.util.spec_from_file_location(
    "m47", os.path.join(os.path.dirname(__file__), "47_eastasian_recheck.py"))
m47 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m47)
cox, z2p = m47.cox, m47.z2p


def load(fn, tcol, ecol=None, filt=None, expr="SERPING1", zscore=True, event_fn=None):
    rows, vals = [], []
    for r in csv.DictReader(open(os.path.join(DATA, fn), encoding="utf-8"), delimiter="\t"):
        if filt and not filt(r):
            continue
        try:
            t = float(r[tcol])
            x = float(r[expr])
            e = int(event_fn(r)) if event_fn else int(float(r[ecol]) > 0)
        except (ValueError, TypeError, KeyError):
            continue
        if t < 0:          # keep t == 0: zero-time deaths are events
            continue
        rows.append([t, e, x])
        vals.append(x)
    if zscore and vals:
        m = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))
        rows = [(t, e, (x - m) / sd) for t, e, x in rows]
    return rows


def fit_all(rows):
    """Breslow (47 solver) + Efron (statsmodels PHReg) cross-check; returns Breslow."""
    b, se, p, n, ev = cox(rows)
    hr, lo, hi = math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)
    from statsmodels.duration.hazard_regression import PHReg
    arr = np.asarray(rows, dtype=float)
    res = PHReg(arr[:, 0], arr[:, 2:3], status=arr[:, 1], ties="efron").fit()
    be, see = float(res.params[0]), float(res.bse[0])
    he, cle, che = math.exp(be), math.exp(be - 1.96 * see), math.exp(be + 1.96 * see)
    return dict(hr=hr, lo=lo, hi=hi, p=p, n=n, ev=ev, efron=(he, cle, che))


tex = open(TEX, encoding="utf-8").read()

# Round 2 R3M1: GSE39582 所有对比限定肿瘤样本（19 例非瘤黏膜剔除，series matrix source_name）
import gzip as _gz
_src39582 = {}
with _gz.open("02_Data/GEO/GSE39582_series_matrix.txt.gz", "rt", errors="ignore") as _f:
    _gsms = []
    for _line in _f:
        if _line.startswith("!Sample_geo_accession"):
            _gsms = [v.strip('"') for v in _line.rstrip().split("\t")[1:]]
        if _line.startswith("!Sample_source_name_ch1"):
            _src39582 = dict(zip(_gsms, [v.strip('"') for v in _line.rstrip().split("\t")[1:]])); break
def _is_tumor39582(s):
    return "non tumoral" not in _src39582.get(s, "").lower()


def tex_near(anchor, pattern, span=420):
    i = tex.find(anchor)
    if i < 0:
        return None
    m = re.search(pattern, tex[i:i + span])
    return m.groups() if m else None


HR_CI_P = r"HR = ([\d.]+)(?: per SD, 95\\% CI | \()([\d.]+)--([\d.]+), \$P = ([\d.]+)\$"
HR_P = r"HR = ([\d.]+) per SD, \$P = ([\d.]+)\$"

cohorts = [
    # name, endpoint, group, rows, manuscript (hr, lo, hi, p) parsed from tex
    ("GSE71187 (China)", "OS", "EAS",
     load("gse71187_serping1.tsv", "surv_year", "event",
          filt=lambda r: "Cancer survival" in (r.get("tissue") or "")),
     tex_near("GSE71187 ($n = 52$", HR_CI_P)),
    ("GSE143985 (Japan)", "DFS", "EAS",
     load("gse143985_serping1.tsv", "dfs_time", "dfs_event",
          filt=lambda r: re.match(r"^ColonCancer \d+$", r.get("title") or "")),
     tex_near("GSE143985 ($n = 85$", HR_CI_P)),
    ("GSE192667 (Japan)", "OS", "EAS",
     load("gse192667_serping1.tsv", "os", "event"),
     tex_near("GSE192667 ($n = 89$", HR_CI_P)),
    # cBioPortal SERPING1_z is PanCancer-referenced (mean 0.025, sd 1.026 here);
    # "per SD" requires the within-cohort SD -> re-z reproduces tex HR 1.153 exactly
    ("TCGA COAD/READ", "OS", "EUR",
     load("cbioportal_serping1.tsv", "OS_months", "OS_event", expr="SERPING1_z", zscore=True),
     tex_near("TCGA COAD/READ ($n = 588$", HR_P)),
    ("GSE39582", "OS", "EUR",
     load("gse39582_serping1_clinical.tsv", "os_months", "os_event",
          filt=lambda r: r["os_event"] in ("0", "1") and _is_tumor39582(r.get("sample", ""))),
     tex_near("In GSE39582 (562", HR_P, span=600)),
    ("GSE14333", "DFS", "EUR",
     load("gse14333_serping1.tsv", "dfs_time",
          filt=lambda r: r["dfs_time"] not in ("NA", ""),
          event_fn=lambda r: r["dfs_cens"] == "0"),
     tex_near("In GSE14333 ($n = 290$", HR_CI_P)),
]

print("=" * 78)
print("Fig12a recomputation (Breslow = 47 solver; Efron = lifelines cross-check)")
rows_a = []
for name, ep, grp, rows, ms in cohorts:
    f = fit_all(rows)
    he, cle, che = f["efron"]
    print(f"{name} {ep}: n={f['n']} events={f['ev']} | Breslow HR={f['hr']:.4f} "
          f"({f['lo']:.4f}-{f['hi']:.4f}) P={f['p']:.4g} | Efron HR={he:.4f} ({cle:.4f}-{che:.4f})")
    if ms and len(ms) == 4:
        mhr, mlo, mhi, mp = (float(v) for v in ms)
        for tag, mv, rv in (("HR", mhr, f["hr"]), ("lo", mlo, f["lo"]), ("hi", mhi, f["hi"])):
            if abs(mv - rv) > 0.002:
                print(f"  WARNING {tag}: manuscript {mv} vs recomputed {rv:.4f} differs > 0.002")
        hr, lo, hi, pstr = mhr, mlo, mhi, ms[3]
        ci_recomp = False
        print(f"  manuscript (tex): HR={mhr} ({mlo}-{mhi}) P={mp} -> plotted (3rd-decimal rule)")
    elif ms and len(ms) == 2:
        mhr, mp = float(ms[0]), ms[1]
        if abs(mhr - f["hr"]) > 0.002:
            print(f"  WARNING HR: manuscript {mhr} vs recomputed {f['hr']:.4f}")
        hr, lo, hi, pstr = mhr, f["lo"], f["hi"], mp
        ci_recomp = True
        print(f"  manuscript (tex): HR={mhr} P={mp}; CI from recomputation (not in tex) -> daggered")
    else:
        hr, lo, hi, pstr = f["hr"], f["lo"], f["hi"], f"{f['p']:.3g}"
        ci_recomp = True
        print("  manuscript value not found in tex -> plotted recomputation")
    pv = float(pstr)
    key = "risk" if pv < 0.05 else "neutral"
    star = "***" if pv < 1e-3 else "**" if pv < 0.01 else "*" if pv < 0.05 else ""
    dag = "†" if ci_recomp else ""
    rows_a.append((f"{name}\n{ep} · n={f['n']}, {f['ev']} events",
                   hr, lo, hi, key, f"{hr:.3f} ({lo:.3f}–{hi:.3f}){dag}{star}\n{fmt_p(pv)}"))
print("[a] row colors:", [(r[0].split(" · ")[0], r[4]) for r in rows_a])

# ---- MSI / MMR contrasts -----------------------------------------------------
def mwu(a, b):
    u0 = sstats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=False)
    u1 = sstats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=True)
    return u0.pvalue, u1.pvalue


def med(v):
    s = sorted(v)
    n = len(s)
    return (s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0)


def pick_p(ptex, p_recomp, label):
    """Panel-(a)-style tolerance guard for panel-(b) P values: keep the tex P
    only if it equals the recomputation rounded at the tex's displayed
    precision; otherwise draw the recomputed P (47_ tie-corrected asymptotic
    MWU, no continuity correction). Prints which source was drawn."""
    if ptex is None:
        return fmt_p(p_recomp)
    mant, _, exp = ptex.partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    tol = 0.5 * 10 ** (-dec + (int(exp) if exp else 0))
    delta = abs(float(ptex) - p_recomp)
    if delta <= tol:
        print(f"[b] {label}: P drawn = tex {ptex} (recomputed {p_recomp:.4g}, "
              f"delta {delta:.2g} <= tol {tol:.1g})")
        return fmt_p(float(ptex))
    print(f"[b] {label}: P drawn = recomputed {p_recomp:.3g} (tex {ptex} REJECTED, "
          f"delta {delta:.2g} > tol {tol:.1g}) -- manuscript text needs sync")
    return fmt_p(p_recomp)


print("=" * 78)
msi_panels = []
# GSE143985 (EAS): MSI_H vs MSS, whole-tissue arrays only
gH, gL = [], []
for r in csv.DictReader(open(os.path.join(DATA, "gse143985_serping1.tsv"), encoding="utf-8"), delimiter="\t"):
    if not re.match(r"^ColonCancer \d+$", r.get("title") or ""):
        continue
    ms = (r.get("msi_status") or "").upper()
    try:
        x = float(r["SERPING1"])
    except (ValueError, TypeError):
        continue
    if re.search(r"MSI[_ -]?H|MSI-HIGH|MSI HIGH", ms):
        gH.append(x)
    elif re.search(r"MSS|MSI[_ -]?L", ms):
        gL.append(x)
p0, p1 = mwu(gH, gL)
ptex = tex_near("GSE143985 (HR", r"MSI-H \$P = ([\d.]+)\$")
ptex = ptex[0] if ptex else None
print(f"GSE143985 MSI-H n={len(gH)} median={med(gH):.3f} vs MSS n={len(gL)} median={med(gL):.3f} | "
      f"MWU P(no continuity, =47)={p0:.4g} P(continuity)={p1:.4g} | tex P={ptex}")
msi_panels.append(("GSE143985 (EAS)", "MSI-H", "MSS", gH, gL, "SERPING1 (Affy intensity)",
                   pick_p(ptex, p0, "GSE143985 MSI")))
# GSE39582 (EUR): dMMR vs pMMR
gH, gL = [], []
for r in csv.DictReader(open(os.path.join(DATA, "gse39582_serping1.tsv"), encoding="utf-8"), delimiter="\t"):
    try:
        x = float(r["SERPING1"])
    except (ValueError, TypeError):
        continue
    if not _is_tumor39582(r.get("sample", "")):
        continue
    if r["mmr"] == "dMMR":
        gH.append(x)
    elif r["mmr"] == "pMMR":
        gL.append(x)
p0, p1 = mwu(gH, gL)
ptex = tex_near("dMMR] $n = 75$", r"\$P = ([\d.]+)\\times10\^\{-(\d+)\}\$")
if ptex is None:
    ptex = tex_near("dMMR n = 75", r"\$P = ([\d.]+)\\times10\^\{-(\d+)\}\$")
ptex = f"{ptex[0]}e-{ptex[1]}" if ptex else None
print(f"GSE39582 dMMR n={len(gH)} median={med(gH):.3f} vs pMMR n={len(gL)} median={med(gL):.3f} | "
      f"MWU P(no continuity)={p0:.4g} P(continuity)={p1:.4g} | tex P={ptex}")
msi_panels.append(("GSE39582 (EUR)", "dMMR", "pMMR", gH, gL, "SERPING1 (log2)",
                   pick_p(ptex, p0, "GSE39582 MMR")))
# TCGA (EUR): MANTIS >= 0.4 vs < 0.4
gH, gL = [], []
for r in csv.DictReader(open(os.path.join(DATA, "serping1_subtypes.tsv"), encoding="utf-8"), delimiter="\t"):
    try:
        m, x = float(r["msi"]), float(r["SERPING1_z"])
    except (ValueError, TypeError):
        continue
    (gH if m >= 0.4 else gL).append(x)
p0, p1 = mwu(gH, gL)
ptex = tex_near("median z = 0.11", r"\$P = ([\d.]+)\\times10\^\{-(\d+)\}\$")
ptex = f"{ptex[0]}e-{ptex[1]}"
print(f"TCGA MSI-H n={len(gH)} median={med(gH):.4f} vs MSS n={len(gL)} median={med(gL):.4f} | "
      f"MWU P(no continuity)={p0:.4g} P(continuity)={p1:.4g} | tex P={ptex}")
msi_panels.append(("TCGA (EUR)", "MSI-H", "MSS", gH, gL, "SERPING1 (z-score)",
                   pick_p(ptex, p0, "TCGA MSI")))

# ---- GSE71222 metastasis (summary read from the tsv, recomputed as check) ----
print("=" * 78)
samp, summ = [], {}
for line in open(os.path.join(DATA, "gse71222_serping1_metastasis.tsv"), encoding="utf-8"):
    p = line.rstrip("\n").split("\t")
    if p[0].startswith("GSM"):
        samp.append((p[1], float(p[2])))
    elif p[0] == "#" and len(p) > 2 and p[1] != "summary":
        summ[p[1]] = p[2:]
xd = [v for g, v in samp if g == "distant"]
xn = [v for g, v in samp if g == "none"]
mx, my = np.mean(xd), np.mean(xn)
vx, vy = np.var(xd, ddof=1), np.var(xn, ddof=1)
t = (mx - my) / math.sqrt(vx / len(xd) + vy / len(xn))
pw = math.erfc(abs(t) / math.sqrt(2))
sp = math.sqrt(((len(xd) - 1) * vx + (len(xn) - 1) * vy) / (len(xd) + len(xn) - 2))
d = (mx - my) / sp
p0, p1 = mwu(xd, xn)
print(f"GSE71222 distant n={len(xd)} mean={mx:.4f} vs none n={len(xn)} mean={my:.4f} | "
      f"Welch t={t:.3f} P={pw:.4g} | MWU P(no continuity)={p0:.4g} | Cohen d={d:.3f}")
print(f"  tsv summary: distant_n={summ['distant_n'][0]} none_n={summ['none_n'][0]} "
      f"welch_t={summ['welch_t'][0]} p={summ['welch_t'][2]} mwu_z={summ['mwu_z'][0]} "
      f"p={summ['mwu_z'][2]} cohens_d={summ['cohens_d'][0]} probes={summ['probes'][0]}")
assert abs(float(summ["welch_t"][0]) - t) < 0.01 and abs(float(summ["cohens_d"][0]) - d) < 0.01
p_welch_tex, p_mwu_tex, d_tex = summ["welch_t"][2], summ["mwu_z"][2], summ["cohens_d"][0]

# ---- 8-cohort primary-CRC distant metastasis + hepatic microenvironment data --
print("=" * 78)
met_rows = list(csv.DictReader(
    open(os.path.join(DATA, "crc_metastasis_primary_8cohorts.tsv"), encoding="utf-8"),
    delimiter="\t"
))
met_summary = json.load(open(os.path.join(DATA, "crc_metastasis_summary.json"), encoding="utf-8"))
micro_rows = list(csv.DictReader(
    open(os.path.join(DATA, "crc_liver_met_microenvironment.tsv"), encoding="utf-8"),
    delimiter="\t"
))
# Cross-check GSE71222 against archived tsv
g71 = next(r for r in met_rows if r["cohort"].startswith("GSE71222"))
assert abs(float(g71["cohens_d"]) - d) < 0.005, "GSE71222 Cohen d mismatch vs archived tsv"
print(f"[c] Loaded {len(met_rows)} primary-CRC metastasis cohorts: "
      f"pooled RE g={met_summary['pool_all']['g_re']:+.3f} "
      f"({met_summary['pool_all']['lo_re']:+.3f}..{met_summary['pool_all']['hi_re']:+.3f}), "
      f"P={met_summary['pool_all']['p_re']:.3g}, I2={met_summary['pool_all']['I2']:.1f}%")

# Organize microenvironment cohorts for panel d
g69_groups = {k: [] for k in ("Normal_colon", "Primary_M0", "Primary_M1", "Liver_met", "Normal_liver")}
g69_by_pt = {}
g28_groups = {k: [] for k in ("Primary_CRC", "Non_liver_met", "Liver_met")}
for r in micro_rows:
    v = float(r["expr"])
    if r["cohort"] == "GSE6988_Korea" and r["group"] in g69_groups:
        g69_groups[r["group"]].append(v)
        g69_by_pt.setdefault(r["patient_or_gsm"], {})[r["group"]] = v
    elif r["cohort"] == "GSE28702_Japan" and r["group"] in g28_groups:
        g28_groups[r["group"]].append(v)
g69_pairs = [(dpt["Primary_M1"], dpt["Liver_met"]) for dpt in g69_by_pt.values()
             if "Primary_M1" in dpt and "Liver_met" in dpt]
print(f"[d] GSE6988 Korea pairs={len(g69_pairs)}, groups={{k: len(v) for k, v in g69_groups.items()}}")
print(f"[d] GSE28702 Japan groups={{k: len(v) for k, v in g28_groups.items()}}")

# ================================ figure =====================================
fig = plt.figure(figsize=(7.0, 9.05))
gs = fig.add_gridspec(3, 1, height_ratios=[0.96, 0.62, 1.38])
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[1, 0])

# ---- (a) forest --------------------------------------------------------------
y = np.array([6.0, 5.0, 4.0, 2.0, 1.0, 0.0])
for i, (lab, hr, lo, hi, key, ann) in enumerate(rows_a):
    if i % 2 == 0:
        ax_a.axhspan(y[i] - 0.44, y[i] + 0.44, color="#F7F8FA", lw=0, zorder=0)
    col = C[key]
    ax_a.errorbar(hr, y[i], xerr=[[hr - lo], [hi - hr]], fmt="o", color=col, ecolor=col,
                  elinewidth=1.25, ms=5.5, capsize=2.8, mec="white", mew=0.6, zorder=3)
    ax_a.text(0.985, y[i], ann, va="center", ha="right", fontsize=7.3, color=INK,
              transform=ax_a.get_yaxis_transform(), linespacing=1.32)
ax_a.axvline(1.0, color=NULL, lw=0.95, ls="--", zorder=1)
ax_a.axhline(3.15, color="#CFD5DC", lw=0.85, zorder=1)
ax_a.text(0.01, 6.60, "East Asian", fontsize=7.6, fontweight="bold", color=INK, va="bottom",
          transform=ax_a.get_yaxis_transform())
ax_a.text(0.01, 2.52, "Predominantly European (contrast)", fontsize=7.6, fontweight="bold",
          color=INK, va="bottom", transform=ax_a.get_yaxis_transform())
ax_a.set_yticks(y)
ax_a.set_yticklabels([r[0] for r in rows_a], fontsize=7.4)
ax_a.set_xscale("log")
ax_a.set_xlim(0.60, 4.65)
ax_a.set_xticks([0.7, 1.0, 1.5, 2.0, 3.0, 4.0])
ax_a.set_xticklabels(["0.7", "1.0", "1.5", "2.0", "3.0", "4.0"], fontsize=7.4)
ax_a.xaxis.set_minor_locator(plt.NullLocator())
ax_a.xaxis.set_minor_formatter(NullFormatter())
ax_a.set_ylim(-0.62, 7.16)
ax_a.set_xlabel("Hazard ratio per SD SERPING1 (log scale)", fontsize=8.0)
ax_a.set_title("Survival replication: wide CIs, no significant East Asian effect", fontsize=8.5, pad=7)
ax_a.tick_params(axis="y", length=0)
ax_a.grid(axis="x", color=GRID, lw=0.55, zorder=0)
ax_a.set_axisbelow(True)
panel_label(ax_a, "a", x=-0.25, y=1.10)
foot = ax_a.text(0.0, -0.22, "† CI recomputed (Breslow, within-cohort per SD); unmarked estimates & CIs as reported in text.",
                 transform=ax_a.transAxes, fontsize=7.0, color="#4A4A4A", va="top", ha="left")

# ---- (b) MSI/MMR contrasts, one mini-ax per cohort (units differ) ------------
ax_b.axis("off")
ax_b.set_xticks([])
ax_b.set_yticks([])
panel_label(ax_b, "b", x=-0.25, y=1.18)   # left gutter: clear of mini-ax titles
sgs = gs[1, 0].subgridspec(1, 3, wspace=0.64)
mini_axes = []
for k, (title, labH, labL, gH, gL, ylab, ptex) in enumerate(msi_panels):
    ax = fig.add_subplot(sgs[0, k])
    mini_axes.append(ax)
    bp = ax.boxplot([gH, gL], widths=0.50, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=1.15), whiskerprops=dict(color=INK, lw=0.8),
                    capprops=dict(color=INK, lw=0.8))
    for patch, col in zip(bp["boxes"], (C["risk"], C["protect"])):
        patch.set_facecolor(col)
        patch.set_alpha(0.45)
        patch.set_edgecolor(col)
    rng = np.random.default_rng(7)
    for j, (g, col) in enumerate(((gH, C["risk"]), (gL, C["protect"]))):
        ax.scatter(j + 1 + rng.uniform(-0.09, 0.09, len(g)), g, s=4.2, color=col,
                   alpha=0.62, lw=0, zorder=3)
    lo_v = min(min(gH), min(gL))
    hi_v = max(max(gH), max(gL))
    sp_v = hi_v - lo_v
    ax.set_ylim(lo_v - 0.06 * sp_v, hi_v + 0.30 * sp_v)
    ax.set_xticks([1, 2])
    ax.set_xticklabels([f"{labH}\nn={len(gH)}", f"{labL}\nn={len(gL)}"], fontsize=7.3)
    ax.set_ylabel(ylab, fontsize=7.3)
    ax.set_title(title, fontsize=7.9, pad=5)
    ax.text(0.5, 0.96, f"{ptex}", transform=ax.transAxes, ha="center", va="top",
            fontsize=7.0, color=INK,
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#E2E5EA", alpha=0.92))
    ax.tick_params(axis="both", labelsize=7.2)
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
ax_b.set_title("MSI-H / dMMR enrichment: replicated in EUR, not in EAS (n=5)",
               fontsize=8.5, pad=16)

# ---- Row 2: side-by-side (c) 8-cohort primary metastasis forest + (d) lesion site --
bot_gs = gs[2, 0].subgridspec(1, 2, width_ratios=[1.16, 1.00], wspace=0.40)
ax_c = fig.add_subplot(bot_gs[0, 0])
d_gs = bot_gs[0, 1].subgridspec(2, 1, height_ratios=[1.22, 0.90], hspace=0.56)
ax_d1 = fig.add_subplot(d_gs[0, 0])
ax_d2 = fig.add_subplot(d_gs[1, 0])

# ---- (c) 8-cohort primary-tumour distant metastasis forest -------------------
eas_rows = [r for r in met_rows if r["ancestry"] == "EAS"]
eur_rows = [r for r in met_rows if r["ancestry"] == "EUR"]
short_labels = {
    "GSE71222 (Japan)": "GSE71222 (JP, 26/126)",
    "GSE21510 (Japan)": "GSE21510 (JP, 23/76)",
    "GSE6988 (Korea)": "GSE6988 (KR, 25/20)",
    "TCGA COAD/READ": "TCGA IV (83/488)",
    "GSE39582 (France)": "GSE39582 M1 (61/482)",
    "GSE14333 (Australia)": "GSE14333 D (61/229)",
    "GSE17536 (USA)": "GSE17536 IV (39/138)",
    "GSE41258 (USA)": "GSE41258 M1 (57/125)",
}
ys_eas = [10.0, 9.0, 8.0]
ys_eur = [6.0, 5.0, 4.0, 3.0, 2.0]
y_pool = 0.25

all_c_rows = list(zip(ys_eas, eas_rows)) + list(zip(ys_eur, eur_rows))
for idx, (yi, r) in enumerate(all_c_rows):
    if idx % 2 == 0:
        ax_c.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
    g = float(r["hedges_g"])
    lo = float(r["ci_lo"])
    hi = float(r["ci_hi"])
    pw = float(r["welch_p"])
    col = C["protect"] if r["ancestry"] == "EAS" else "#6E7B8B"
    ax_c.errorbar(g, yi, xerr=[[g - lo], [hi - g]], fmt="o", color=col, ecolor=col,
                  elinewidth=1.15, ms=4.8, capsize=2.3, mec="white", mew=0.5, zorder=3)
    ax_c.text(0.985, yi, f"{g:+.2f} ($P$={pw:.2f})", va="center", ha="right",
              fontsize=6.7, color=INK, transform=ax_c.get_yaxis_transform())

# Pooled RE diamond
pl = met_summary["pool_all"]
ax_c.axhspan(y_pool - 0.62, y_pool + 0.52, color="#EEF2F7", lw=0, zorder=0)
diamond = Polygon([
    (pl["lo_re"], y_pool), (pl["g_re"], y_pool + 0.30),
    (pl["hi_re"], y_pool), (pl["g_re"], y_pool - 0.30)
], closed=True, facecolor="#1F3A5F", edgecolor="#1F3A5F", lw=0.8, zorder=4)
ax_c.add_patch(diamond)
ax_c.text(0.985, y_pool,
          f"{pl['g_re']:+.2f} [{pl['lo_re']:+.2f}, {pl['hi_re']:+.2f}]\n"
          f"$P$={pl['p_re']:.2f} · $I^2$={pl['I2']:.0f}%",
          va="center", ha="right", fontsize=6.4, fontweight="bold", color="#1F3A5F",
          transform=ax_c.get_yaxis_transform(), linespacing=1.25)

ax_c.axvline(0.0, color=NULL, lw=0.9, ls="--", zorder=1)
ax_c.axhline(7.15, color="#CFD5DC", lw=0.75, zorder=1)
ax_c.axhline(1.18, color="#8A96A3", lw=0.85, zorder=1)
ax_c.text(0.01, 10.62, "East Asian (n=296)", fontsize=7.0, fontweight="bold",
          color=C["protect"], va="bottom", transform=ax_c.get_yaxis_transform())
ax_c.text(0.01, 6.55, "Predominantly European (n=1,763)", fontsize=7.0, fontweight="bold",
          color="#4A5568", va="bottom", transform=ax_c.get_yaxis_transform())

ax_c.set_yticks(ys_eas + ys_eur + [y_pool])
ax_c.set_yticklabels(
    [short_labels[r["cohort"]] for r in eas_rows + eur_rows] + ["Pooled RE (n=2,059)"],
    fontsize=6.9
)
ax_c.get_yticklabels()[-1].set_fontweight("bold")
ax_c.get_yticklabels()[-1].set_color("#1F3A5F")
ax_c.set_xlim(-0.78, 1.56)
ax_c.set_xticks([-0.6, -0.3, 0.0, 0.3, 0.6])
ax_c.set_xticklabels(["−0.6", "−0.3", "0", "+0.3", "+0.6"], fontsize=7.1)
ax_c.set_ylim(-0.72, 11.35)
ax_c.set_xlabel("Hedges' g (Metastatic − Non-metastatic)", fontsize=7.5)
ax_c.set_title("Primary-CRC distant metastasis: 8/8 null", fontsize=8.1, pad=6)
ax_c.tick_params(axis="y", length=0)
ax_c.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax_c.set_axisbelow(True)
panel_label(ax_c, "c", x=-0.56, y=1.08)

# ---- (d) Hepatic microenvironment contrast: Korea GSE6988 + Japan GSE28702 ---
def draw_bracket(ax, x1, x2, y_top, h, text, col=INK, fs=6.3):
    ax.plot([x1, x1, x2, x2], [y_top - h, y_top, y_top, y_top - h], color=col, lw=0.75)
    ax.text((x1 + x2) / 2.0, y_top + 0.02 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            text, ha="center", va="bottom", fontsize=fs, color=col)

# d1: Korea GSE6988 5-tissue staircase (deduplicated colorectal adenocarcinoma)
g69_order = [
    ("Normal_colon", "Norm\ncolon", "#7B93A8"),
    ("Primary_M0", "Prim\nM0", C["protect"]),
    ("Primary_M1", "Prim\nM1", C["hl"]),
    ("Liver_met", "Liver\nmet", C["risk"]),
    ("Normal_liver", "Norm\nliver", "#7F2704"),
]
g69_data = [g69_groups[k] for k, _, _ in g69_order]
bp1 = ax_d1.boxplot(g69_data, widths=0.52, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=1.1), whiskerprops=dict(color=INK, lw=0.75),
                    capprops=dict(color=INK, lw=0.75))
for patch, (_, _, col) in zip(bp1["boxes"], g69_order):
    patch.set_facecolor(col)
    patch.set_alpha(0.38)
    patch.set_edgecolor(col)
rng1 = np.random.default_rng(19)
for j, (k, _, col) in enumerate(g69_order, start=1):
    vals = g69_groups[k]
    ax_d1.scatter(j + rng1.uniform(-0.11, 0.11, len(vals)), vals, s=7.5, color=col,
                  alpha=0.72, lw=0, zorder=3)
# Subtle paired lines connecting Primary_M1 (x=3) -> Liver_met (x=4)
for v_pm, v_lm in g69_pairs:
    ax_d1.plot([3.12, 3.88], [v_pm, v_lm], color="#9AA5B1", lw=0.45, alpha=0.45, zorder=2)

ax_d1.set_ylim(-0.6, 8.65)
ax_d1.set_xticks(range(1, 6))
ax_d1.set_xticklabels([f"{lab}\n({len(g69_groups[k])})" for k, lab, _ in g69_order], fontsize=6.4)
ax_d1.set_ylabel("SERPING1\n(log ratio)", fontsize=7.0)
ax_d1.set_title("Korea GSE6988: hepatic gradient", fontsize=7.8, pad=5)
ax_d1.tick_params(axis="y", labelsize=6.8)
ax_d1.grid(axis="y", color=GRID, lw=0.5, zorder=0)
ax_d1.set_axisbelow(True)
p_m1m0 = float(next(r for r in met_rows if r["cohort"].startswith("GSE6988"))["welch_p"])
p_pair = met_summary["gse6988_adeno"]["paired_wilcoxon_p"]
p_nl = met_summary["gse6988_adeno"]["nl_vs_liv"]["welch_p"]
draw_bracket(ax_d1, 2.0, 2.95, 3.55, 0.20, f"n.s. ({p_m1m0:.2f})", col="#5A6470", fs=6.0)
draw_bracket(ax_d1, 3.05, 3.92, 6.02, 0.20, f"21/25 ↑\n{fmt_p(p_pair)}", col=C["risk"], fs=5.9)
draw_bracket(ax_d1, 4.08, 5.0, 7.62, 0.20, fmt_p(p_nl), col="#7F2704", fs=5.9)
panel_label(ax_d1, "d", x=-0.26, y=1.18)

# d2: Japan GSE28702 Primary vs Non-liver met vs Liver met
g28_order = [
    ("Primary_CRC", "Primary\nCRC", C["protect"]),
    ("Non_liver_met", "Non-liver\nmet", C["neutral"]),
    ("Liver_met", "Liver\nmet", C["risk"]),
]
g28_data = [g28_groups[k] for k, _, _ in g28_order]
bp2 = ax_d2.boxplot(g28_data, widths=0.46, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=1.1), whiskerprops=dict(color=INK, lw=0.75),
                    capprops=dict(color=INK, lw=0.75))
for patch, (_, _, col) in zip(bp2["boxes"], g28_order):
    patch.set_facecolor(col)
    patch.set_alpha(0.40)
    patch.set_edgecolor(col)
rng2 = np.random.default_rng(23)
for j, (k, _, col) in enumerate(g28_order, start=1):
    vals = g28_groups[k]
    ax_d2.scatter(j + rng2.uniform(-0.10, 0.10, len(vals)), vals, s=8.0, color=col,
                  alpha=0.72, lw=0, zorder=3)
ax_d2.set_ylim(5.8, 12.15)
ax_d2.set_xticks([1, 2, 3])
ax_d2.set_xticklabels([f"{lab}\n(n={len(g28_groups[k])})" for k, lab, _ in g28_order], fontsize=6.6)
ax_d2.set_ylabel("SERPING1\n(log2)", fontsize=7.0)
ax_d2.set_title("Japan GSE28702: site specificity", fontsize=7.8, pad=5)
ax_d2.tick_params(axis="y", labelsize=6.8)
ax_d2.grid(axis="y", color=GRID, lw=0.5, zorder=0)
ax_d2.set_axisbelow(True)
p28_nl = met_summary["gse28702_japan"]["nonliv_vs_prim"]["welch_p"]
p28_lv = met_summary["gse28702_japan"]["liv_vs_prim"]["welch_p"]
g28_lv = met_summary["gse28702_japan"]["liv_vs_prim"]["hedges_g"]
draw_bracket(ax_d2, 1.0, 2.0, 10.65, 0.16, f"n.s. ({p28_nl:.2f})", col="#5A6470", fs=6.1)
draw_bracket(ax_d2, 1.0, 3.0, 11.42, 0.16, f"g={g28_lv:+.2f}, {fmt_p(p28_lv)}", col=C["risk"], fs=6.1)

fig.subplots_adjust(left=0.23, right=0.98, top=0.96, bottom=0.055, wspace=0.34, hspace=0.54)

# ---- position verification by computed bounding boxes (not by eye) ----------
fig.canvas.draw()
rend = fig.canvas.get_renderer()
for tag, ax_ref in (("b", ax_b), ("c", ax_c), ("d", ax_d1)):
    letter = [t for t in ax_ref.texts if t.get_text() == tag][0]
    lb = letter.get_window_extent(rend)
    others = [("b main title", ax_b.title), ("c title", ax_c.title),
              ("d1 title", ax_d1.title), ("d2 title", ax_d2.title),
              ("a xlabel", ax_a.xaxis.label), ("a footnote", foot)]
    others += [(f"mini title {i}", a.title) for i, a in enumerate(mini_axes)]
    others += [(f"mini ylabel {i}", a.yaxis.label) for i, a in enumerate(mini_axes)]
    for name, t in others:
        ob = t.get_window_extent(rend)
        hit = not (lb.x1 < ob.x0 or ob.x1 < lb.x0 or lb.y1 < ob.y0 or ob.y1 < lb.y0)
        assert not hit, f"panel letter {tag} overlaps {name}"
fb = foot.get_window_extent(rend)
xb = ax_a.xaxis.label.get_window_extent(rend)
assert fb.y1 < xb.y0, "footnote overlaps panel a xlabel"
print("[pos] all panel letters (b, c, d) and footnote verified clear of overlaps")

save(fig, "Fig12_eastasian_clinical_replication")

# ---- color verification by pixel counting (not by eye) -----------------------
from PIL import Image
im = np.asarray(Image.open(os.path.join(ROOT, "03_Analysis", "figures",
                                        "Fig12_eastasian_clinical_replication.png")).convert("RGB"))
for name in ("risk", "protect", "neutral"):
    tgt = np.array([int(C[name][i:i + 2], 16) for i in (1, 3, 5)])
    n = int((np.abs(im.astype(int) - tgt).max(axis=2) <= 12).sum())
    print(f"[color] {name} {C[name]}: {n} pixels")

# ---- units audit (time columns; no time axis is plotted, labels only) --------
print("=" * 78)
r14 = [float(r["dfs_time"]) for r in csv.DictReader(open(os.path.join(DATA, "gse143985_serping1.tsv"), encoding="utf-8"), delimiter="\t") if r["dfs_time"] not in ("NA", "")]
r33 = [float(r["dfs_time"]) for r in csv.DictReader(open(os.path.join(DATA, "gse14333_serping1.tsv"), encoding="utf-8"), delimiter="\t") if r["dfs_time"] not in ("NA", "")]
print("units audit: gse71187 surv_year = 'survival (year)' [years]; "
      "gse39582 os_months = 'os.delay (months)' [months]; "
      "gse192667 os = 'overall survival (os) (month)' [months]; "
      f"TCGA OS_months [months]; gse143985 dfs_time ({min(r14):.0f}-{max(r14):.0f}) and "
      f"gse14333 dfs_time ({min(r33):.2f}-{max(r33):.2f}): unit NOT explicit in GEO source fields "
      "-> figure labels endpoints (OS/DFS) only, never time units")
