#!/usr/bin/env python3
"""SERPING1 × 临床亚型：肿瘤vs正常 + MSI + 左右半（cBioPortal COADREAD）
输出：03_Analysis/data/serping1_subtypes.tsv
"""
import urllib.request, json, csv
import numpy as np
from scipy import stats

base = "https://www.cbioportal.org/api"
study = "coadread_tcga_pan_can_atlas_2018"

# 表达（patientId -> z）
expr = {}
with open("03_Analysis/data/cbioportal_serping1.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        expr[r["patient"]] = float(r["SERPING1_z"])

# 临床（sampleId -> {SAMPLE_TYPE, MSI, SITE}）
clin = json.load(urllib.request.urlopen(
    base + f"/studies/{study}/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED", timeout=60))
by_sample = {}
for c in clin:
    sid = c["sampleId"]
    a = c.get("clinicalAttributeId")
    by_sample.setdefault(sid, {})[a] = c.get("value")

rows = []
for sid, d in by_sample.items():
    pid = sid[:12]
    if pid not in expr:
        continue
    rows.append({
        "sample": sid, "patient": pid, "SERPING1_z": expr[pid],
        "type": d.get("SAMPLE_TYPE", ""),
        "msi": d.get("MSI_SCORE_MANTIS", ""),
        "site": d.get("TUMOR_TISSUE_SITE", ""),
    })

def fstat(groups):
    vals = [[r["SERPING1_z"] for r in rows if g(r)] for g in groups]
    vals = [v for v in vals if len(v) >= 3]
    if len(vals) < 2:
        return None
    return stats.kruskal(*vals)

# 1) 肿瘤 vs 正常
tumor = [r for r in rows if "Tumor" in r["type"] or "Metastatic" in r["type"]]
normal = [r for r in rows if "Normal" in r["type"]]
print(f"=== 肿瘤 vs 正常 ===")
print(f"肿瘤 n={len(tumor)} 中位z={np.median([r['SERPING1_z'] for r in tumor]):.2f} | "
      f"正常 n={len(normal)} 中位z={np.median([r['SERPING1_z'] for r in normal]):.2f}")
if len(normal) >= 3:
    p = stats.mannwhitneyu([r["SERPING1_z"] for r in tumor], [r["SERPING1_z"] for r in normal]).pvalue
    print(f"Mann-Whitney p = {p:.3g}")

# 2) MSI-H vs MSS（MANTIS 阈值 0.4）
msih = [r for r in rows if r["msi"] not in ("", "NA") and float(r["msi"]) >= 0.4]
mss = [r for r in rows if r["msi"] not in ("", "NA") and float(r["msi"]) < 0.4]
print(f"\n=== MSI-H vs MSS（MANTIS≥0.4）===")
print(f"MSI-H n={len(msih)} 中位z={np.median([r['SERPING1_z'] for r in msih]):.2f} | "
      f"MSS n={len(mss)} 中位z={np.median([r['SERPING1_z'] for r in mss]):.2f}")
if len(msih) >= 3 and len(mss) >= 3:
    p = stats.mannwhitneyu([r["SERPING1_z"] for r in msih], [r["SERPING1_z"] for r in mss]).pvalue
    print(f"Mann-Whitney p = {p:.3g}")

# 3) 左右半
RIGHT = ["Cecum", "Ascending", "Hepatic Flexure", "Transverse"]
LEFT = ["Splenic Flexure", "Descending", "Sigmoid"]
right = [r for r in rows if any(k in r["site"] for k in RIGHT)]
left = [r for r in rows if any(k in r["site"] for k in LEFT)]
print(f"\n=== 右半 vs 左半 ===")
print(f"右半 n={len(right)} 中位z={np.median([r['SERPING1_z'] for r in right]):.2f} | "
      f"左半 n={len(left)} 中位z={np.median([r['SERPING1_z'] for r in left]):.2f}")
if len(right) >= 3 and len(left) >= 3:
    p = stats.mannwhitneyu([r["SERPING1_z"] for r in right], [r["SERPING1_z"] for r in left]).pvalue
    print(f"Mann-Whitney p = {p:.3g}")

with open("03_Analysis/data/serping1_subtypes.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=["sample", "patient", "SERPING1_z", "type", "msi", "site"])
    w.writeheader(); w.writerows(rows)
print("\n写出: serping1_subtypes.tsv")
