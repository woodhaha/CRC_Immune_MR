#!/usr/bin/env python3
"""Export reproducible CRC metastasis tables for Figure S2 panels c & d:
  1) 03_Analysis/data/crc_metastasis_primary_8cohorts.tsv
     Primary-tumour SERPING1 in distant metastasis (M1 / Stage IV / Dukes D) vs
     non-metastatic primary CRC (M0 / Stage I-III / Dukes A-C) across 8 truly
     independent cohorts (3 East Asian + 5 Predominantly European) + random- and
     fixed-effects pooled Hedges' g (DerSimonian-Laird / inverse-variance).
  2) 03_Analysis/data/crc_liver_met_microenvironment.tsv
     Patient-/sample-level SERPING1 across lesion sites & normal liver/colon in
     Korea GSE6988 (adenocarcinoma, deduplicated per patient: Normal Colon,
     Primary M0, Primary M1, Liver Met, Normal Liver) and Japan GSE28702
     (Primary CRC, Non-Liver Met, Liver Met), plus summary check of France
     GSE49355 and USA GSE41258.

Raw GEO series matrices are cached in 02_Data/GEO/ (copied from scratch or
downloaded directly from NCBI GEO FTP if absent).
Usage: python 03_Analysis/scripts/99_export_crc_metastasis_cohorts.py
"""
import csv
import gzip
import json
import math
import os
import re
import shutil
import time
import urllib.request

import numpy as np
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "03_Analysis", "data")
GEO_DIR = os.path.join(ROOT, "02_Data", "GEO")
os.makedirs(GEO_DIR, exist_ok=True)


def ensure_geo(gse):
    fn = f"{gse}_series_matrix.txt.gz"
    dest = os.path.join(GEO_DIR, fn)
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        return dest
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/matrix/{fn}"
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=45) as r, open(dest, "wb") as f:
                shutil.copyfileobj(r, f)
            return dest
        except Exception as e:
            if attempt == 4:
                raise RuntimeError(f"Failed downloading {gse}: {e}")
            time.sleep(2 * (attempt + 1))


def parse_geo_matrix(gz_path, target_probes):
    gsms, titles, src1, src2 = [], [], [], []
    ch1, ch2 = [], []
    pvals = {}
    in_tab = False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not in_tab:
                if line.startswith("!Sample_geo_accession"):
                    gsms = [v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    titles = [v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_source_name_ch1"):
                    src1 = [v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_source_name_ch2"):
                    src2 = [v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    ch1.append([v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]])
                elif line.startswith("!Sample_characteristics_ch2"):
                    ch2.append([v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]])
                elif line.startswith("!series_matrix_table_begin"):
                    in_tab = True
                    f.readline()
            else:
                if line.startswith("!series_matrix_table_end"):
                    break
                tab = line.find("\t")
                if tab < 0:
                    continue
                pid = line[:tab].strip('"')
                if pid in target_probes:
                    vals = []
                    for v in line[tab + 1:].rstrip("\r\n").split("\t"):
                        s = v.strip('"')
                        try:
                            vals.append(float(s))
                        except ValueError:
                            vals.append(float("nan"))
                    pvals[pid] = vals
    return gsms, titles, src1, src2, ch1, ch2, pvals


def hedges_g_stats(a, b):
    """Return exact Hedges' g (small-sample bias-corrected SMD), SE, 95% CI,
    Cohen's d, Welch t/P, and asymptotic tie-corrected MWU P (no continuity)."""
    a = np.asarray([v for v in a if not math.isnan(v)], float)
    b = np.asarray([v for v in b if not math.isnan(v)], float)
    n1, n2 = len(a), len(b)
    m1, m2 = float(np.mean(a)), float(np.mean(b))
    v1, v2 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    df = n1 + n2 - 2
    sp = math.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / df)
    d = (m1 - m2) / sp
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    g = J * d
    se_g = math.sqrt((n1 + n2) / (n1 * n2) + (g ** 2) / (2.0 * (n1 + n2)))
    ci_lo, ci_hi = g - 1.96 * se_g, g + 1.96 * se_g
    wt = stats.ttest_ind(a, b, equal_var=False)
    mwu = stats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=False)
    return dict(
        n_met=n1, n_nomet=n2,
        med_met=float(np.median(a)), med_nomet=float(np.median(b)),
        cohens_d=d, hedges_g=g, se_g=se_g, ci_lo=ci_lo, ci_hi=ci_hi,
        welch_t=float(wt.statistic), welch_p=float(wt.pvalue),
        mwu_p=float(mwu.pvalue),
    )


def meta_pool(rows):
    """Inverse-variance fixed-effects and DerSimonian-Laird random-effects meta."""
    gs = np.array([r["hedges_g"] for r in rows], float)
    vs = np.array([r["se_g"] ** 2 for r in rows], float)
    w_fe = 1.0 / vs
    g_fe = float(np.sum(w_fe * gs) / np.sum(w_fe))
    se_fe = math.sqrt(1.0 / float(np.sum(w_fe)))
    z_fe = g_fe / se_fe
    p_fe = math.erfc(abs(z_fe) / math.sqrt(2.0))
    Q = float(np.sum(w_fe * (gs - g_fe) ** 2))
    k = len(rows)
    df = max(k - 1, 1)
    p_Q = float(1.0 - stats.chi2.cdf(Q, df)) if k > 1 else 1.0
    I2 = max(0.0, (Q - df) / Q * 100.0) if (k > 1 and Q > 0) else 0.0
    C_dl = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2 = max(0.0, (Q - df) / C_dl) if (k > 1 and C_dl > 0) else 0.0
    w_re = 1.0 / (vs + tau2)
    g_re = float(np.sum(w_re * gs) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z_re = g_re / se_re
    p_re = math.erfc(abs(z_re) / math.sqrt(2.0))
    return dict(
        k=k, n_met=sum(r["n_met"] for r in rows), n_nomet=sum(r["n_nomet"] for r in rows),
        g_fe=g_fe, se_fe=se_fe, lo_fe=g_fe - 1.96 * se_fe, hi_fe=g_fe + 1.96 * se_fe, p_fe=p_fe,
        g_re=g_re, se_re=se_re, lo_re=g_re - 1.96 * se_re, hi_re=g_re + 1.96 * se_re, p_re=p_re,
        Q=Q, p_Q=p_Q, I2=I2, tau2=tau2,
    )


primary_rows = []
microenv_records = []

# ---- 1. GSE71222 (Japan, EAS, GPL570, archived TSV) --------------------------
xd, xn = [], []
for line in open(os.path.join(DATA, "gse71222_serping1_metastasis.tsv"), encoding="utf-8"):
    p = line.rstrip("\n").split("\t")
    if p[0].startswith("GSM"):
        (xd if p[1] == "distant" else xn).append(float(p[2]))
s = hedges_g_stats(xd, xn)
primary_rows.append(dict(
    cohort="GSE71222 (Japan)", ancestry="EAS", platform="GPL570 (bulk)",
    contrast="Distant met vs None", **s
))

# ---- 2. GSE21510 (Japan TMDU, EAS, GPL570; Synchronous Met vs None) ----------
p21 = ensure_geo("GSE21510")
gsms, _, _, _, ch1, _, pv = parse_geo_matrix(p21, {"200986_at"})
x21 = np.asarray(pv["200986_at"], float)
met_c = next(c for c in ch1 if any("metastasis:" in v.lower() for v in c))
tis_c = next(c for c in ch1 if any("tissue:" in v.lower() for v in c))
# Primary cancer samples (104 LCM + 19 bulk): synchronous metastasis vs none
m_sync = [x21[i] for i in range(len(gsms)) if "cancer" in tis_c[i].lower() and met_c[i].lower() == "metastasis: metastasis"]
m_none = [x21[i] for i in range(len(gsms)) if "cancer" in tis_c[i].lower() and met_c[i].lower() == "metastasis: none"]
m_any = [x21[i] for i in range(len(gsms)) if "cancer" in tis_c[i].lower() and met_c[i].lower() in ("metastasis: metastasis", "metastasis: metastatic recurrence")]
s21_sync = hedges_g_stats(m_sync, m_none)
s21_any = hedges_g_stats(m_any, m_none)
print(f"GSE21510 check: SyncMet vs None g={s21_sync['hedges_g']:+.3f} P={s21_sync['welch_p']:.3g}; "
      f"AnyMet+Rec vs None g={s21_any['hedges_g']:+.3f} P={s21_any['welch_p']:.3g}")
primary_rows.append(dict(
    cohort="GSE21510 (Japan)", ancestry="EAS", platform="GPL570 (LCM+bulk)",
    contrast="Sync met vs None", **s21_sync
))

# ---- 3. GSE6988 (Korea Yonsei, EAS, GPL4811; colorectal adenocarcinoma) ------
p69 = ensure_geo("GSE6988")
gsms, titles, _, src2, _, ch2, pv = parse_geo_matrix(p69, {"4457", "17040"})
mat69 = np.nanmean(np.vstack([pv["4457"], pv["17040"]]), axis=0)
hist = ch2[0]
# Filter strictly to colorectal adenocarcinoma & matched normal colon / normal liver
# (exclude 1 squamous-cell carcinoma patient and 1 GIST patient)
by_pt = {}
for i, s_id in enumerate(src2):
    m = re.match(r"^([A-Z0-9]+?)([TLNY])2?$", s_id)
    if not m:
        continue
    h = hist[i].lower()
    if "squamous" in h or "squamouse" in h or "stromal tumor" in h:
        continue
    pt, kind = m.group(1), m.group(2)
    by_pt.setdefault(pt, {}).setdefault(kind, []).append(float(mat69[i]))

g69_pm1, g69_pm0, g69_liv, g69_nc, g69_nl = [], [], [], [], []
g69_paired_m1_liv = []
for pt, d in sorted(by_pt.items()):
    if "N" in d:
        v = float(np.nanmean(d["N"]))
        g69_nc.append(v)
        microenv_records.append(dict(cohort="GSE6988_Korea", patient_or_gsm=pt, group="Normal_colon", expr=v))
    if "T" in d:
        v = float(np.nanmean(d["T"]))
        if "L" in d:
            g69_pm1.append(v)
            vl = float(np.nanmean(d["L"]))
            g69_paired_m1_liv.append((v, vl))
            microenv_records.append(dict(cohort="GSE6988_Korea", patient_or_gsm=pt, group="Primary_M1", expr=v))
        else:
            g69_pm0.append(v)
            microenv_records.append(dict(cohort="GSE6988_Korea", patient_or_gsm=pt, group="Primary_M0", expr=v))
    if "L" in d:
        vl = float(np.nanmean(d["L"]))
        g69_liv.append(vl)
        microenv_records.append(dict(cohort="GSE6988_Korea", patient_or_gsm=pt, group="Liver_met", expr=vl))
    if "Y" in d:
        vy = float(np.nanmean(d["Y"]))
        g69_nl.append(vy)
        microenv_records.append(dict(cohort="GSE6988_Korea", patient_or_gsm=pt, group="Normal_liver", expr=vy))

s69 = hedges_g_stats(g69_pm1, g69_pm0)
primary_rows.append(dict(
    cohort="GSE6988 (Korea)", ancestry="EAS", platform="GPL4811 (2-ch)",
    contrast="Primary w/ LivMet vs M0", **s69
))
w_paired = stats.wilcoxon([b - a for a, b in g69_paired_m1_liv])
s69_liv_vs_pm1 = hedges_g_stats(g69_liv, g69_pm1)
s69_nl_vs_liv = hedges_g_stats(g69_nl, g69_liv)
s69_prim_vs_nc = hedges_g_stats(g69_pm0 + g69_pm1, g69_nc)
print(f"GSE6988 (adeno-only): PrimM1(n={len(g69_pm1)}, med={np.median(g69_pm1):.3f}) vs PrimM0(n={len(g69_pm0)}, med={np.median(g69_pm0):.3f}): "
      f"g={s69['hedges_g']:+.3f} Welch P={s69['welch_p']:.3g} MWU P={s69['mwu_p']:.3g}")
print(f"GSE6988 paired LiverMet(med={np.median(g69_liv):.3f}) vs PrimM1(med={np.median(g69_pm1):.3f}): "
      f"{sum(b>a for a,b in g69_paired_m1_liv)}/{len(g69_paired_m1_liv)} higher, Wilcoxon P={w_paired.pvalue:.3g}, g={s69_liv_vs_pm1['hedges_g']:+.3f}")
print(f"GSE6988 NormalLiver(n={len(g69_nl)}, med={np.median(g69_nl):.3f}) vs LiverMet: Welch P={s69_nl_vs_liv['welch_p']:.3g}, g={s69_nl_vs_liv['hedges_g']:+.3f}")

# ---- 4. TCGA COAD/READ (EUR/US, RNA-seq, Stage IV vs I-III) ------------------
clin = {r["patient"]: r["stage"] for r in csv.DictReader(open(os.path.join(DATA, "tcga_clin_for_cox.tsv")), delimiter="\t")}
m1, m0 = [], []
for r in csv.DictReader(open(os.path.join(DATA, "cbioportal_serping1.tsv")), delimiter="\t"):
    st = clin.get(r["patient"], "NA")
    if st in ("NA", ""):
        continue
    try:
        x = float(r["SERPING1_z"])
    except ValueError:
        continue
    if "Stage IV" in st:
        m1.append(x)
    elif any(k in st for k in ("Stage I", "Stage II", "Stage III")):
        m0.append(x)
primary_rows.append(dict(
    cohort="TCGA COAD/READ", ancestry="EUR", platform="RNA-seq",
    contrast="Stage IV vs I-III", **hedges_g_stats(m1, m0)
))

# ---- 5. GSE39582 (France, EUR, GPL570 tumor-only, M1 vs M0) ------------------
expr39 = {r["sample"]: float(r["SERPING1"]) for r in csv.DictReader(open(os.path.join(DATA, "gse39582_serping1_clinical.tsv")), delimiter="\t")}
gsms39, mstage39, src39 = [], [], []
with gzip.open(os.path.join(GEO_DIR, "GSE39582_series_matrix.txt.gz"), "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsms39 = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_source_name_ch1"):
            src39 = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1") and "tnm.m" in line.lower():
            mstage39 = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
m1, m0 = [], []
for g, sr, ms in zip(gsms39, src39, mstage39):
    if "non tumoral" in sr.lower() or g not in expr39:
        continue
    val = ms.split(":")[-1].strip().upper()
    if val in ("M1", "1"):
        m1.append(expr39[g])
    elif val in ("M0", "0"):
        m0.append(expr39[g])
primary_rows.append(dict(
    cohort="GSE39582 (France)", ancestry="EUR", platform="GPL570 (tumor-only)",
    contrast="M1 vs M0", **hedges_g_stats(m1, m0)
))

# ---- 6. GSE14333 (Australia, EUR, GPL570, Dukes D vs A-C) --------------------
m1, m0 = [], []
for r in csv.DictReader(open(os.path.join(DATA, "gse14333_serping1.tsv")), delimiter="\t"):
    try:
        x = float(r["SERPING1"])
    except ValueError:
        continue
    if r["dukes"] == "D":
        m1.append(x)
    elif r["dukes"] in ("A", "B", "C"):
        m0.append(x)
primary_rows.append(dict(
    cohort="GSE14333 (Australia)", ancestry="EUR", platform="GPL570",
    contrast="Dukes D vs A-C", **hedges_g_stats(m1, m0)
))

# ---- 7. GSE17536 (USA Moffitt, EUR, GPL570, AJCC Stage 4 vs 1-3) -------------
p17 = ensure_geo("GSE17536")
gsms, _, _, _, ch1, _, pv = parse_geo_matrix(p17, {"200986_at"})
x17 = np.asarray(pv["200986_at"], float)
stg_c = next(c for c in ch1 if any("ajcc_stage:" in v.lower() for v in c))
m1 = [x17[i] for i in range(len(gsms)) if stg_c[i].strip().endswith("4")]
m0 = [x17[i] for i in range(len(gsms)) if stg_c[i].strip().endswith(("1", "2", "3"))]
primary_rows.append(dict(
    cohort="GSE17536 (USA)", ancestry="EUR", platform="GPL570",
    contrast="Stage 4 vs 1-3", **hedges_g_stats(m1, m0)
))

# ---- 8. GSE41258 (USA MSKCC, EUR, GPL96, Primary M1 vs M0) -------------------
p41 = ensure_geo("GSE41258")
gsms, _, _, _, ch1, _, pv = parse_geo_matrix(p41, {"200986_at"})
x41 = np.log2(np.maximum(np.asarray(pv["200986_at"], float), 1.0))
tis_c = next(c for c in ch1 if any("tissue:" in v.lower() for v in c))
inc_c = next(c for c in ch1 if any("included in analysis:" in v.lower() for v in c))
m_c = next(c for c in ch1 if any(v.lower().startswith("m:") for v in c))
m1 = [x41[i] for i in range(len(gsms)) if "yes" in inc_c[i].lower() and tis_c[i].lower() == "tissue: primary tumor" and "1" in m_c[i]]
m0 = [x41[i] for i in range(len(gsms)) if "yes" in inc_c[i].lower() and tis_c[i].lower() == "tissue: primary tumor" and "0" in m_c[i]]
primary_rows.append(dict(
    cohort="GSE41258 (USA)", ancestry="EUR", platform="GPL96",
    contrast="Primary M1 vs M0", **hedges_g_stats(m1, m0)
))

# ---- Extra lesion-site cohort: GSE28702 (Japan, GPL570) ----------------------
p28 = ensure_geo("GSE28702")
gsms, _, _, _, ch1, _, pv = parse_geo_matrix(p28, {"200986_at"})
x28 = np.log2(np.maximum(np.asarray(pv["200986_at"], float), 1.0))
les_c = next(c for c in ch1 if any("lesion:" in v.lower() for v in c))
loc_c = next(c for c in ch1 if any("location:" in v.lower() for v in c))
g28_prim, g28_nonliv, g28_liv = [], [], []
for i, g in enumerate(gsms):
    if "primary" in les_c[i].lower():
        g28_prim.append(float(x28[i]))
        microenv_records.append(dict(cohort="GSE28702_Japan", patient_or_gsm=g, group="Primary_CRC", expr=float(x28[i])))
    elif "metastasis" in les_c[i].lower():
        if "liver" in loc_c[i].lower():
            g28_liv.append(float(x28[i]))
            microenv_records.append(dict(cohort="GSE28702_Japan", patient_or_gsm=g, group="Liver_met", expr=float(x28[i])))
        else:
            g28_nonliv.append(float(x28[i]))
            microenv_records.append(dict(cohort="GSE28702_Japan", patient_or_gsm=g, group="Non_liver_met", expr=float(x28[i])))
s28_liv = hedges_g_stats(g28_liv, g28_prim)
s28_nonliv = hedges_g_stats(g28_nonliv, g28_prim)
print(f"GSE28702 (Japan): LiverMet(n={len(g28_liv)}, med={np.median(g28_liv):.3f}) vs Primary(n={len(g28_prim)}, med={np.median(g28_prim):.3f}): "
      f"g={s28_liv['hedges_g']:+.3f} Welch P={s28_liv['welch_p']:.3g} MWU P={s28_liv['mwu_p']:.3g}")
print(f"GSE28702 (Japan): NonLiverMet(n={len(g28_nonliv)}, med={np.median(g28_nonliv):.3f}) vs Primary: "
      f"g={s28_nonliv['hedges_g']:+.3f} Welch P={s28_nonliv['welch_p']:.3g} MWU P={s28_nonliv['mwu_p']:.3g}")

# ---- Meta-analysis pooling ---------------------------------------------------
pool_all = meta_pool(primary_rows)
pool_eas = meta_pool([r for r in primary_rows if r["ancestry"] == "EAS"])
pool_eur = meta_pool([r for r in primary_rows if r["ancestry"] == "EUR"])
print("\n=== Pooled Primary-CRC Distant Metastasis Meta-Analysis ===")
for label, pl in [("All 8 cohorts", pool_all), ("EAS 3 cohorts", pool_eas), ("EUR 5 cohorts", pool_eur)]:
    print(f"  {label:15s}: n={pl['n_met']}+{pl['n_nomet']}={pl['n_met']+pl['n_nomet']} | "
          f"RE g={pl['g_re']:+.3f} ({pl['lo_re']:+.3f}..{pl['hi_re']:+.3f}) P={pl['p_re']:.3g} | "
          f"FE g={pl['g_fe']:+.3f} P={pl['p_fe']:.3g} | Q={pl['Q']:.2f} (P_Q={pl['p_Q']:.3g}) I2={pl['I2']:.1f}%")

# ---- Write outputs -----------------------------------------------------------
out_prim = os.path.join(DATA, "crc_metastasis_primary_8cohorts.tsv")
fields = ["cohort", "ancestry", "platform", "contrast", "n_met", "n_nomet",
          "med_met", "med_nomet", "cohens_d", "hedges_g", "se_g", "ci_lo", "ci_hi",
          "welch_t", "welch_p", "mwu_p"]
with open(out_prim, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader()
    for r in primary_rows:
        w.writerow(r)

out_micro = os.path.join(DATA, "crc_liver_met_microenvironment.tsv")
with open(out_micro, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["cohort", "patient_or_gsm", "group", "expr"], delimiter="\t")
    w.writeheader()
    for r in microenv_records:
        w.writerow(r)

out_json = os.path.join(DATA, "crc_metastasis_summary.json")
with open(out_json, "w", encoding="utf-8") as f:
    json.dump(dict(
        pool_all=pool_all, pool_eas=pool_eas, pool_eur=pool_eur,
        gse6988_adeno=dict(
            n_nc=len(g69_nc), n_pm0=len(g69_pm0), n_pm1=len(g69_pm1),
            n_liv=len(g69_liv), n_nl=len(g69_nl),
            paired_higher=sum(b > a for a, b in g69_paired_m1_liv),
            paired_total=len(g69_paired_m1_liv),
            paired_wilcoxon_p=float(w_paired.pvalue),
            liv_vs_pm1=s69_liv_vs_pm1, nl_vs_liv=s69_nl_vs_liv,
            prim_vs_nc=s69_prim_vs_nc,
        ),
        gse28702_japan=dict(
            n_prim=len(g28_prim), n_nonliv=len(g28_nonliv), n_liv=len(g28_liv),
            liv_vs_prim=s28_liv, nonliv_vs_prim=s28_nonliv,
        ),
    ), f, indent=2)

print(f"\nWrote:\n  {out_prim}\n  {out_micro}\n  {out_json}")
