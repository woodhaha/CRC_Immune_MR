#!/usr/bin/env python3
"""SERPING1 在 TCGA COADREAD 的表达 + 生存（cBioPortal API，快）
输出：03_Analysis/data/cbioportal_serping1.tsv
"""
import urllib.request, json, csv

base = "https://www.cbioportal.org/api"
study = "coadread_tcga_pan_can_atlas_2018"
prof = "coadread_tcga_pan_can_atlas_2018_rna_seq_v2_mrna_median_Zscores"
slid = "coadread_tcga_pan_can_atlas_2018_rna_seq_v2_mrna"

# 1) SERPING1 (Entrez 710) mRNA z-scores（GET 端点）
url = base + f"/molecular-profiles/{prof}/molecular-data?sampleListId={slid}&entrezGeneId=710"
expr = json.load(urllib.request.urlopen(url, timeout=60))
pat_expr = {e["patientId"]: float(e["value"]) for e in expr}
print(f"SERPING1 表达样本数: {len(pat_expr)}")

# 2) 临床 OS
clin = json.load(urllib.request.urlopen(
    base + f"/studies/{study}/clinical-data?clinicalDataType=PATIENT&projection=DETAILED", timeout=60))
os_month, os_status = {}, {}
for c in clin:
    if c.get("clinicalAttributeId") == "OS_MONTHS":
        os_month[c["patientId"]] = c["value"]
    if c.get("clinicalAttributeId") == "OS_STATUS":
        os_status[c["patientId"]] = c["value"]

# 3) 合并
rows = []
for pid, z in pat_expr.items():
    if pid in os_month and pid in os_status and os_month[pid] not in ("NA", "", None):
        try:
            m = float(os_month[pid])
            ev = 1 if os_status[pid].startswith("1:") else 0
            rows.append((pid, z, m, ev))
        except ValueError:
            continue
print(f"有生存数据的样本: {len(rows)}")

with open("03_Analysis/data/cbioportal_serping1.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["patient", "SERPING1_z", "OS_months", "OS_event"])
    w.writerows(rows)
print("写出: 03_Analysis/data/cbioportal_serping1.tsv")
