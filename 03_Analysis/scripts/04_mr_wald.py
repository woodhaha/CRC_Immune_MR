#!/usr/bin/env python3
"""Stage 2 — 免疫 cis-pQTL -> 消化道癌 Wald-ratio MR（CRC + 胃）
暴露：CKB 东亚 cis-pQTL（hg38, effect allele=EA, beta_exp=per EA）
结局：BBJ（hg19, effect allele=Allele2, 已由 rs6983267 验证方向）
流程：liftover hg38->hg19 -> (CHR,POS) join -> 等位对齐 -> Wald ratio -> BH-FDR
输出：03_Analysis/data/mr_results.tsv
"""
import csv, os
from math import sqrt
from pyliftover import LiftOver
from scipy import stats

BASE = os.path.join("02_Data", "GWAS")
CHAIN = os.path.join(BASE, "hg38ToHg19.over.chain.gz")
INST = os.path.join("03_Analysis", "data", "immune_cis_pqtl_instruments_gene.tsv")
OUT = os.path.join("03_Analysis", "data", "mr_results.tsv")
lo = LiftOver(CHAIN)

# 载入基因级工具变量 + liftover
inst = []
with open(INST, encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        res = lo.convert_coordinate("chr" + r["CHR"], int(r["BP"]))
        if res:
            r["c19"], r["p19"] = int(res[0][0].replace("chr", "")), res[0][1]
        else:
            r["c19"], r["p19"] = None, None
        inst.append(r)

def load_out(fn):
    d = {}
    with open(fn, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            d[(int(r["CHR"]), int(r["POS"]))] = r
    return d
out = {"CRC": load_out(os.path.join("03_Analysis", "data", "outcome_CC.tsv")),
       "GC": load_out(os.path.join("03_Analysis", "data", "outcome_GC.tsv"))}

def wald(EA, REF, b_exp, se_exp, o):
    """对齐结局 beta 到暴露 effect allele(EA)，返回 Wald ratio。
    SE 用完整 delta-method（含暴露不确定项）：SE=|b_mr|*sqrt((se_out/b_out)^2+(se_exp/b_exp)^2)。
    单 IV 强工具下暴露项极小，P 近似等于工具处结局 GWAS P（见 Methods/Limitations）。"""
    oEA, oOA, b_out, se_out = o["effect_allele"], o["other_allele"], float(o["beta"]), float(o["se"])
    if oEA == EA:
        pass
    elif oEA == REF:      # 结局 effect allele = 暴露的另一等位 -> 翻转
        b_out = -b_out
    else:
        return None        # 多等位/链方向不明确，跳过
    b_mr = b_out / b_exp
    se_mr = abs(se_out / b_exp) if b_out == 0 else abs(b_mr) * sqrt((se_out / b_out) ** 2 + (se_exp / b_exp) ** 2)
    p = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
    return b_mr, se_mr, p, o["SNP"]

results = []
n_mhc = 0
for r in inst:
    if r["c19"] is None:
        continue
    # MHC 排除：chr6:25.5-34.0Mb（hg38）复杂 LD 致假因果（Nature Comms 2025 同规）
    if r["CHR"] == "6" and 25500000 <= int(float(r["BP"])) <= 34000000:
        n_mhc += 1
        continue
    key = (r["c19"], r["p19"])
    b_exp = float(r["BETA"])
    EA, REF = r["EA"], r["REF"]
    for oname in ("CRC", "GC"):
        o = out[oname].get(key)
        if o is None:
            continue
        w = wald(EA, REF, b_exp, float(r["SE"]), o)
        if w is None:
            continue
        b_mr, se_mr, p, snp = w
        results.append({"gene": r["gene"], "outcome": oname, "snp": snp,
                        "b_exp": b_exp, "b_out": float(o["beta"]),
                        "beta_mr": b_mr, "se_mr": se_mr, "pval": p,
                        "OR": pow(2.718281828459045, b_mr)})

# BH FDR（按 outcome 分组）
def bh_fdr(ps):
    n = len(ps)
    order = sorted(range(n), key=lambda i: ps[i])
    adj = [1.0] * n
    for rank, i in enumerate(order, 1):
        adj[i] = min(ps[i] * n / rank, 1.0)
    for i in range(n - 2, -1, -1):
        adj[order[i]] = min(adj[order[i]], adj[order[i + 1]])
    return adj

for oname in ("CRC", "GC"):
    idx = [i for i, r in enumerate(results) if r["outcome"] == oname]
    ps = [results[i]["pval"] for i in idx]
    adjs = bh_fdr(ps)
    for i, a in zip(idx, adjs):
        results[i]["fdr"] = a

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(results[0].keys()))
    w.writeheader()
    w.writerows(results)

n_sig = sum(1 for r in results if r["fdr"] < 0.05)
print(f"MR 完成：{len(results)} 条（基因×结局），FDR<0.05 显著 {n_sig} 条")
print(f"MHC 区排除基因: {n_mhc}")
print("写出:", OUT)
