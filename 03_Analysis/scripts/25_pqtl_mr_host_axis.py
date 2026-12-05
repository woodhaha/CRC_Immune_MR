#!/usr/bin/env python3
"""宿主轴 24 基因 cis-pQTL (CKB 东亚 SomaScan) -> BBJ CC Wald-ratio MR。
东亚→东亚匹配，蛋白层（近表型）。输出 host_axis_pqtl_mr.tsv
"""
import zipfile, gzip, csv, os
from math import sqrt
from scipy import stats
import pandas as pd

HOST_AXIS = ["FFAR2","FFAR3","HCAR2","NR1H4","GPBAR1","NR1I2","TLR2","TLR4","TLR5","TLR9",
             "OCLN","TJP1","CLDN1","CLDN2","CLDN4","NOD2","MYD88","NFKB1","AHR",
             "IL6","TNF","CXCL8","CDKN2A","REG4"]
XLSX = "02_Data/pQTL/CKB_pQTL_supplementary_tables.xlsx"
OUT = "F:/Researching/CRC_Microbiota/03_Analysis/host_axis/host_axis_pqtl_mr.tsv"

# 1) CKB pQTL: ST2 (Aptamer->gene) + ST3 (lead pQTL)
st2 = pd.read_excel(XLSX, sheet_name="ST2", skiprows=1)[["Aptamer", "Entrez Gene Name"]]
st2.columns = ["Aptamer", "gene"]
st3 = pd.read_excel(XLSX, sheet_name="ST3", skiprows=1)
cis = st3[st3["cis_trans"].astype(str).str.lower() == "cis"].merge(st2, on="Aptamer", how="left")
# 蛋白名优先，空则用 ST2 映射
cis["gene"] = cis["Protein"].where(cis["Protein"].astype(str).str.strip() != "", cis["gene"])
cis = cis[cis["gene"].isin(HOST_AXIS)]
cis["F"] = (cis["BETA"] / cis["SE"]) ** 2
# 每基因取最强 cis-pQTL (min P)
cis = cis.sort_values("P").groupby("gene", as_index=False).first()
print(f"宿主轴基因有 CKB cis-pQTL: {len(cis)} / {len(HOST_AXIS)}")
print("缺失:", sorted(set(HOST_AXIS) - set(cis["gene"])))

# 2) BBJ CC 抽结局（CHR+POS 匹配）
target = {(int(r.CHR), int(r.BP)): g for g, r in cis.set_index("gene").iterrows()}

out = {}
with zipfile.ZipFile("02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip") as z, \
     gzip.open(z.open("hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
        except (ValueError, IndexError):
            continue
        if (ch, pos) in target:
            out[(ch, pos)] = {"EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
                              "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
                              "eaf": float(p[ix["AF_Allele2"]]), "p": float(p[ix["p.value"]])}

# 3) Wald ratio (pQTL BETA/SE 已给出, 直接 b_out / b_exp)
results = []
for g, r in cis.iterrows():
    key = (int(r.CHR), int(r.BP))
    o = out.get(key)
    if o is None:
        continue
    # 等位对齐: pQTL EA vs BBJ effect(Allele2)
    if o["EA"] == r.EA:
        b_out = o["beta"]
    elif o["EA"] == r.REF:
        b_out = -o["beta"]
    else:
        continue
    b_exp = r.BETA
    b_mr = b_out / b_exp
    se_mr = abs(o["se"] / b_exp)
    pv = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
    results.append({"gene": g, "SNP": r.SNP, "F": r.F,
                    "b_exp": b_exp, "b_out": b_out,
                    "beta_mr": b_mr, "se_mr": se_mr, "pval": pv,
                    "OR": 2.718281828459045 ** b_mr})

def bh(ps):
    n = len(ps); order = sorted(range(n), key=lambda i: ps[i]); adj = [1.0]*n
    for rk, i in enumerate(order, 1):
        adj[i] = min(ps[i]*n/rk, 1.0)
    for i in range(n-2, -1, -1):
        adj[order[i]] = min(adj[order[i]], adj[order[i+1]])
    return adj
ps = [r["pval"] for r in results]
for r, a in zip(results, bh(ps)):
    r["fdr"] = a

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(results[0].keys()))
    w.writeheader(); w.writerows(results)

print(f"\n宿主轴 pQTL MR: {len(results)} 条")
for r in sorted(results, key=lambda x: x["pval"]):
    flag = "SIG" if r["fdr"] < 0.05 else ("nom" if r["pval"] < 0.05 else "")
    print(f"  {flag:3s} {r['gene']:8s} OR={r['OR']:.3f} p={r['pval']:.2e} FDR={r['fdr']:.3f} F={r['F']:.1f}")
print("写出:", OUT)
