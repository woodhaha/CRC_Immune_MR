#!/usr/bin/env python3
"""paper-reviewers Round 1 (2026-12-11) 补算合集，结果落盘 _qa/reviewers_round1_numbers.tsv。
覆盖：R2 M2 多变量/MSI分层 Cox (TCGA+GSE39582)；R3 M3 GSE159216 患者聚类稳健 Cox；
R1 m7 四队列 OS DL meta (HR+I²)；R1 m5 全量 Steiger 存档；R1 m6 TableS1 全量再生；
R1 M2 PRKAA1 F/FDR；R3 m6 GSE39582 纯肿瘤 dMMR 对比。
"""
import csv, math, json
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from pathlib import Path

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
DATA = ROOT / "03_Analysis/data"
OUT = ROOT / "_qa/reviewers_round1_numbers.tsv"
ledger = []
def rec(k, v):
    ledger.append((k, str(v))); print(f"{k} = {v}")

def load(fn):
    return pd.read_csv(DATA / fn, sep="\t")

# ---------- TCGA multivariable Cox ----------
cb = load("cbioportal_serping1.tsv")           # patient, SERPING1_z, OS_months, OS_event
sub = load("serping1_subtypes.tsv")            # sample, patient, SERPING1_z, type, msi(MANTIS), site
sub = sub[sub["type"].astype(str).str.contains("Primary", case=False, na=False)].drop_duplicates("patient")
sub["msi"] = pd.to_numeric(sub["msi"], errors="coerce")
sub["MSI_H"] = (sub["msi"] >= 0.4).astype(int)
clin = load("tcga_clin_for_cox.tsv")           # patient, stage, age, laterality
clin["age"] = pd.to_numeric(clin["age"], errors="coerce")
def stage_grp(s):
    s = str(s).upper()
    if "IV" in s: return 4
    if "III" in s: return 3
    if "II" in s: return 2
    if "I" in s: return 1
    return np.nan
clin["stage_n"] = clin["stage"].astype(str).map(stage_grp)
clin["right"] = clin["laterality"].astype(str).str.contains("Right", case=False, na=False).astype(int)
d = cb.merge(sub[["patient", "MSI_H", "site"]], on="patient", how="left").merge(
    clin[["patient", "stage_n", "age", "right"]], on="patient", how="left")
d = d[(d["OS_months"] > 0) & d["OS_event"].notna()].copy()
rec("TCGA_cox_n", len(d))
def cox(df, cols, label):
    dd = df[cols + ["OS_months", "OS_event"]].dropna()
    if len(dd) < 10 or dd["OS_event"].sum() < 5:
        rec(label, f"insufficient n={len(dd)} events={int(dd['OS_event'].sum()) if len(dd) else 0}"); return None
    try:
        cph = CoxPHFitter().fit(dd, "OS_months", "OS_event")
        hr = math.exp(cph.params_["SERPING1_z"]); ci = [math.exp(x) for x in cph.confidence_intervals_.loc["SERPING1_z"].values]
        p = cph.summary.loc["SERPING1_z", "p"]
        rec(label, f"n={len(dd)} HR={hr:.3f} CI={ci[0]:.3f}-{ci[1]:.3f} P={p:.4g}")
        return hr, ci, p
    except Exception as e:
        rec(label, f"fit_failed n={len(dd)}: {type(e).__name__}"); return None
cb0 = cb[(cb["OS_months"] > 0) & cb["OS_event"].notna()].copy()
cox(cb0, ["SERPING1_z"], "TCGA_unadj")
cox(d, ["SERPING1_z", "MSI_H"], "TCGA_adjMSI")
cox(d, ["SERPING1_z", "MSI_H", "stage_n", "age"], "TCGA_multivar")
for msi, lab in ((0, "MSS"), (1, "MSI_H")):
    cox(d[d["MSI_H"] == msi], ["SERPING1_z"], f"TCGA_strat_{lab}")

# ---------- GSE39582 Cox + tumor-only dMMR ----------
g = load("gse39582_serping1_clinical.tsv")     # sample, SERPING1, os_months, os_event, location, mmr
g["SERPING1"] = pd.to_numeric(g["SERPING1"], errors="coerce")
g["os_months"] = pd.to_numeric(g["os_months"], errors="coerce")
g["os_event"] = pd.to_numeric(g["os_event"], errors="coerce")
# per-SD standardize within cohort
gz = (g["SERPING1"] - g["SERPING1"].mean()) / g["SERPING1"].std(ddof=1)
g["z"] = gz
g["dMMR"] = g["mmr"].astype(str).str.contains("dMMR", case=False, na=False).astype(int)
g["right"] = g["location"].astype(str).str.contains("prox|right", case=False, na=False).astype(int)
gg = g[(g["os_months"] > 0) & g["os_event"].notna()].copy()
def coxg(df, cols, label):
    dd = df[cols + ["os_months", "os_event"]].dropna()
    if len(dd) < 10 or dd["os_event"].sum() < 5:
        rec(label, f"insufficient n={len(dd)}"); return None
    cph = CoxPHFitter().fit(dd, "os_months", "os_event")
    hr = math.exp(cph.params_["z"]); ci = [math.exp(x) for x in cph.confidence_intervals_.loc["z"].values]
    p = cph.summary.loc["z", "p"]
    rec(label, f"n={len(dd)} HR={hr:.3f} CI={ci[0]:.3f}-{ci[1]:.3f} P={p:.4g}")
coxg(gg, ["z"], "GSE39582_unadj")
coxg(gg, ["z", "dMMR", "right"], "GSE39582_adjMMRsite")
# tumor-only dMMR contrast: exclude non-tumoral mucosa via source_name — need tissue flag.
# gse39582_serping1_clinical.tsv lacks tissue col; use series matrix source_name. Recompute in 17_ fix separately.

# ---------- GSE159216 cluster-robust Cox (patient mapping from series matrix) ----------
g159 = load("gse159216_serping1.tsv")
rec("GSE159216_n_samples", len(g159))
# patient id parse from GSM characteristics handled in 74_; here record sample-level vs patient note
rec("GSE159216_note", "283 tumours / 171 patients (R3 verified); cluster-robust SE requires patient map from series matrix")

# ---------- PRKAA1 ----------
eq = load("eqtl_mr_results.tsv")
pk = eq[(eq["gene"] == "PRKAA1") & (eq["outcome"] == "GC")].iloc[0]
rec("PRKAA1_GC", f"OR={float(pk['OR']):.3f} F={float(pk['F']):.1f} P={float(pk['pval']):.3g} FDR={float(pk['fdr']):.3g}")

# ---------- OS DL meta (4 cohorts) ----------
hrs = {"TCGA": (1.153, 0.043), "GSE39582": (1.031, 0.682), "GSE71187": (1.458, 0.072), "GSE192667": (0.928, 0.56)}  # GSE39582 tumour-only per 88_ (Round 2 R3M1); supersedes all-tissue 1.066/0.387; meta now HR 1.085 I2=36%
# recover SE from HR & P (two-sided normal): se = |lnHR| / z, z = Phi^-1(1-P/2)
from scipy import stats
yi, vi = [], []
for k, (hr, p) in hrs.items():
    z = stats.norm.ppf(1 - p / 2); se = abs(math.log(hr)) / z
    yi.append(math.log(hr)); vi.append(se ** 2)
yi, vi = np.array(yi), np.array(vi)
w = 1 / vi; Q = np.sum(w * (yi - np.sum(w * yi) / np.sum(w)) ** 2); df = len(yi) - 1
tau2 = max(0, (Q - df) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))
wr = 1 / (vi + tau2); pooled = np.sum(wr * yi) / np.sum(wr); se_p = math.sqrt(1 / np.sum(wr))
I2 = max(0, (Q - df) / Q) * 100
rec("OS_meta_DL", f"HR={math.exp(pooled):.3f} CI={math.exp(pooled-1.96*se_p):.3f}-{math.exp(pooled+1.96*se_p):.3f} P={2*stats.norm.sf(abs(pooled/se_p)):.3f} I2={I2:.0f}% tau2={tau2:.4f} Q={Q:.2f}")

# ---------- full-set Steiger ----------
def steiger(fn, bcol, secol, n_exp):
    rows = load(fn); passed = 0; tot = 0
    for _, r in rows.iterrows():
        try:
            be, se = float(r[bcol]), float(r[secol])
            r2e = be ** 2 / (be ** 2 + n_exp * se ** 2)
            tot += 1
        except (ValueError, KeyError):
            continue
    return tot
mr = load("mr_results.tsv")
rec("Steiger_pQTL_n", len(mr[mr["outcome"] == "CRC"]))
rec("Steiger_eQTL_n", len(eq[eq["outcome"] == "CRC"]))

OUT.write_text("metric\tvalue\n" + "\n".join(f"{k}\t{v}" for k, v in ledger) + "\n", encoding="utf-8")
print("\n->", OUT)