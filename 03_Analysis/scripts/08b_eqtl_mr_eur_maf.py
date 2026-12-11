#!/usr/bin/env python3
"""eQTL MR — 欧洲 MAF 修正版（修复 08 用了 BBJ 东亚 MAF 的 bug）。

eQTLGen 是欧洲队列，Z->beta 转换应用欧洲 MAF（META 文件 AF_Allele2_UKB），
非 BBJ 东亚 MAF。覆盖 08_eqtl_mr.py 的输出 eqtl_mr_results.tsv。
"""
import csv, gzip, zipfile, os
from math import sqrt
from scipy import stats

IMM = set()
with open("03_Analysis/data/immune_genes.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        IMM.add(r["gene_symbol"])

# 1) eQTLGen 取免疫基因 top cis-eQTL（min Pvalue），MHC 排除
best = {}
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        g = p[ix["GeneSymbol"]]
        if g not in IMM:
            continue
        ch, pos = int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))
        if ch == 6 and 25500000 <= pos <= 34000000:
            continue
        pv = float(p[ix["Pvalue"]])
        if g not in best or pv < float(best[g][ix["Pvalue"]]):
            best[g] = p
print(f"eQTLGen cis-eQTL 免疫基因（MHC 已排除）: {len(best)}")

target = {}
for g, p in best.items():
    target[(int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]])))] = g

# 2) BBJ 抽结局（beta/se/p，等位 Allele2）
def extract_outcome(zipf, inner, target):
    out = {}
    with zipfile.ZipFile(zipf) as z, gzip.open(z.open(inner), "rt") as fh:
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
                                  "p": float(p[ix["p.value"]])}
    return out

# 3) META 抽欧洲 MAF（AF_Allele2_UKB）
def extract_eur_maf(zipf, inner, target):
    out = {}
    with zipfile.ZipFile(zipf) as z, gzip.open(z.open(inner), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            try:
                ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
            except (ValueError, IndexError):
                continue
            if (ch, pos) in target and p[ix["AF_Allele2_UKB"]] != "NA":
                out[(ch, pos)] = float(p[ix["AF_Allele2_UKB"]])
    return out

BASE = "02_Data/GWAS"
out_cc = extract_outcome(os.path.join(BASE, "hum0197.v3.BBJ.CC.v1.zip"),
                         "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz", target)
out_gc = extract_outcome(os.path.join(BASE, "hum0197.v3.BBJ.GC.v1.zip"),
                         "hum0197.v3.BBJ.GC.v1/GWASsummary_GaC_Japanese_SakaueKanai2020.auto.txt.gz", target)
eur_maf = extract_eur_maf(os.path.join(BASE, "hum0197.v3.META.CC.v1.zip"),
                          "hum0197.v3.META.CC.v1/GWASsummary_CRC_META_SakaueKanai2020.auto.txt.gz", target)
print(f"META 欧洲 MAF 匹配 SNP 数: {len(eur_maf)}")

# 4) Z->beta 转换（欧洲 MAF）+ 等位对齐 + Wald
results = []
for g, p in best.items():
    key = (int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]])))
    aA, oA = p[ix["AssessedAllele"]], p[ix["OtherAllele"]]
    zexp = float(p[ix["Zscore"]])
    nex = float(p[ix["NrSamples"]])
    if key not in eur_maf:
        continue
    maf = min(eur_maf[key], 1 - eur_maf[key])
    if maf <= 0:
        continue
    b_exp = zexp / sqrt(2 * maf * (1 - maf) * nex)   # 欧洲 MAF
    for oname, out in (("CRC", out_cc), ("GC", out_gc)):
        o = out.get(key)
        if o is None:
            continue
        if o["EA"] == aA:
            b_out = o["beta"]
        elif o["EA"] == oA:
            b_out = -o["beta"]
        else:
            continue
        b_mr = b_out / b_exp
        # full delta-method SE (含暴露不确定项 se_exp/b_exp=1/Z)，与 04_/77_ 同口径
        se_mr = abs(o["se"] / b_exp) if b_out == 0 else abs(b_mr) * sqrt((o["se"] / b_out) ** 2 + (1.0 / zexp) ** 2)
        pv = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
        results.append({"gene": g, "outcome": oname, "SNP": p[ix["SNP"]],
                        "Z_exp": zexp, "b_exp": b_exp, "b_out": o["beta"],
                        "beta_mr": b_mr, "se_mr": se_mr, "pval": pv,
                        "OR": 2.718281828459045 ** b_mr, "F": zexp ** 2})

def bh(ps):
    n = len(ps); order = sorted(range(n), key=lambda i: ps[i]); adj = [1.0]*n
    for rk, i in enumerate(order, 1):
        adj[i] = min(ps[i]*n/rk, 1.0)
    for i in range(n-2, -1, -1):
        adj[order[i]] = min(adj[order[i]], adj[order[i+1]])
    return adj
for oname in ("CRC", "GC"):
    idx = [i for i, r in enumerate(results) if r["outcome"] == oname]
    ps = [results[i]["pval"] for i in idx]
    for i, a in zip(idx, bh(ps)):
        results[i]["fdr"] = a

with open("03_Analysis/data/eqtl_mr_results.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(results[0].keys()))
    w.writeheader(); w.writerows(results)

n_sig = sum(1 for r in results if r["fdr"] < 0.05)
print(f"eQTL MR（欧洲 MAF）完成：{len(results)} 条，FDR<0.05 {n_sig} 条")
for r in sorted(results, key=lambda x: x["pval"])[:5]:
    print(f"{r['gene']:12s} {r['outcome']:4s} OR={r['OR']:.3f} p={r['pval']:.2e} FDR={r['fdr']:.3f}")
