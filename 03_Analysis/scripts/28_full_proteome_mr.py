#!/usr/bin/env python3
"""全蛋白组 cis-pQTL -> CRC Wald-ratio MR（1282 个 cis 蛋白，非仅免疫基因子集）。
暴露：CKB ST3 全部 cis-pQTL（hg38, effect allele=EA）
结局：BBJ CRC（hg19, effect allele=Allele2）
流程：读 ST3 cis -> liftover hg38->hg19 -> 流式抽 BBJ -> 等位对齐 -> Wald -> BH FDR
输出：03_Analysis/data/full_proteome_mr_results.tsv
"""
import csv, os, gzip, zipfile
from math import exp, sqrt
from collections import Counter
from pyliftover import LiftOver
from scipy import stats
import openpyxl

BASE = os.path.join("02_Data", "GWAS")
CHAIN = os.path.join(BASE, "hg38ToHg19.over.chain.gz")
XLSX = os.path.join("02_Data", "pQTL", "CKB_pQTL_supplementary_tables.xlsx")
ZIP = os.path.join(BASE, "hum0197.v3.BBJ.CC.v1.zip")
INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
OUT = os.path.join("03_Analysis", "data", "full_proteome_mr_results.tsv")

lo = LiftOver(CHAIN)

# ---- 1. 读 ST3 cis-pQTL ----
print("读 ST3 cis-pQTL ...")
inst = []
wb = openpyxl.load_workbook(XLSX, read_only=True)
ws = wb["ST3"]
rows = ws.iter_rows(values_only=True)
header_row = next(rows)   # 标题
hdr = next(rows)          # 真实表头
assert hdr[0] == "Aptamer", hdr
for r in rows:
    if r[2] == "cis" and r[3] and r[4] and r[8] and r[12] is not None:
        inst.append({
            "aptamer": r[0], "protein": r[1], "snp": r[3],
            "chr": int(r[4]), "bp": int(r[5]),
            "EA": r[8], "REF": r[9], "eaf": r[10],
            "BETA": float(r[12]), "SE": float(r[13]), "P": float(r[14]),
        })
wb.close()
print(f"cis-pQTL 蛋白: {len(inst)}")

# liftover hg38 -> hg19
for r in inst:
    res = lo.convert_coordinate("chr" + str(r["chr"]), r["bp"])
    if res:
        r["c19"], r["p19"] = int(res[0][0].replace("chr", "")), res[0][1]
    else:
        r["c19"], r["p19"] = None, None
ok_lo = [r for r in inst if r["c19"] is not None]
print(f"liftover 成功: {len(ok_lo)}/{len(inst)}")

# MHC 排除（chr6:25.5-34Mb hg38，与主分析一致）
mhc = [r for r in ok_lo if r["chr"] == 6 and 25500000 <= r["bp"] <= 34000000]
non_mhc = [r for r in ok_lo if not (r["chr"] == 6 and 25500000 <= r["bp"] <= 34000000)]
print(f"MHC 区蛋白: {len(mhc)}；非 MHC 用于 MR: {len(non_mhc)}")

# ---- 2. 流式抽 BBJ CRC 结局 ----
keys = {(r["c19"], r["p19"]): r for r in non_mhc}
out = {}
with zipfile.ZipFile(ZIP) as z, gzip.open(z.open(INNER), "rt") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    idx = {c: i for i, c in enumerate(header)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(float(p[idx["CHR"]])); pos = int(float(p[idx["POS"]]))
        except (ValueError, IndexError):
            continue
        if (c, pos) in keys:
            r = keys[(c, pos)]
            out[id(r)] = {
                "snp": p[idx["SNPID"]], "EA": p[idx["Allele2"]], "OA": p[idx["Allele1"]],
                "beta": float(p[idx["BETA"]]), "se": float(p[idx["SE"]]), "p": float(p[idx["p.value"]]),
            }
print(f"BBJ 结局命中: {len(out)}/{len(non_mhc)}")

# ---- 3. Wald MR + 等位对齐 ----
def wald(EA, REF, b_exp, se_exp, o):
    if o["EA"] == EA:
        b_out = o["beta"]
    elif o["EA"] == REF:
        b_out = -o["beta"]
    else:
        return None
    b_mr = b_out / b_exp
    # full delta-method SE (含暴露不确定项)，与 04_/77_ 同口径
    se_mr = abs(o["se"] / b_exp) if b_out == 0 else abs(b_mr) * sqrt((o["se"] / b_out) ** 2 + (se_exp / b_exp) ** 2)
    p = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
    return b_mr, se_mr, p

results = []
for r in non_mhc:
    o = out.get(id(r))
    if o is None:
        continue
    w = wald(r["EA"], r["REF"], r["BETA"], r["SE"], o)
    if w is None:
        continue
    b_mr, se_mr, p = w
    results.append({"protein": r["protein"], "aptamer": r["aptamer"], "snp": r["snp"],
                    "b_mr": b_mr, "se_mr": se_mr, "pval": p, "OR": exp(b_mr)})

# BH FDR
n = len(results)
order = sorted(range(n), key=lambda i: results[i]["pval"])
fdr = [1.0] * n
for rank, i in enumerate(order, 1):
    fdr[i] = min(results[i]["pval"] * n / rank, 1.0)
for i in range(n - 2, -1, -1):
    fdr[order[i]] = min(fdr[order[i]], fdr[order[i + 1]])
for i in range(n):
    results[i]["fdr"] = fdr[i]

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=["protein", "aptamer", "snp", "b_mr", "se_mr", "pval", "OR", "fdr"])
    w.writeheader()
    w.writerows(results)

# 汇总
bonf = 0.05 / n
n_bonf = sum(1 for r in results if r["pval"] < bonf)
n_fdr = sum(1 for r in results if r["fdr"] < 0.05)
print(f"\n=== 全蛋白组 MR 结果 ===")
print(f"有有效 MR 的蛋白: {n}")
print(f"Bonferroni 显著 (P < {bonf:.2e}): {n_bonf}")
print(f"FDR<0.05 显著: {n_fdr}")
# SERPING1 排名
for r in sorted(results, key=lambda x: x["pval"])[:10]:
    flag = " ***" if r["fdr"] < 0.05 else ""
    print(f"  {r['protein']:12s} OR={r['OR']:.3f} P={r['pval']:.3e} FDR={r['fdr']:.3f}{flag}")
print("写出:", OUT)
