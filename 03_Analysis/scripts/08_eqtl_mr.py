#!/usr/bin/env python3
"""Stage 2b — eQTL 暴露层：免疫基因 cis-eQTL -> CRC/胃 Wald-ratio MR
eQTLGen whole blood cis-eQTL（hg19, N≈31k, Zscore 格式）
结局：BBJ（hg19, effect allele=Allele2）
流程：eQTLGen 取免疫基因 top cis-eQTL -> BBJ 抽结局+MAF -> Z->beta 转换 -> 等位对齐 -> Wald -> BH-FDR
输出：03_Analysis/data/eqtl_mr_results.tsv
"""
import csv, gzip, zipfile, os
from math import sqrt
from scipy import stats

IMM = set()
with open("03_Analysis/data/immune_genes.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        IMM.add(r["gene_symbol"])

# 1) eQTLGen 取免疫基因 top cis-eQTL（min Pvalue）
best = {}  # GeneSymbol -> row dict
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        g = p[ix["GeneSymbol"]]
        if g not in IMM:
            continue
        # MHC 排除：chr6:25.5-34.0Mb（hg19，同 Nature Comms 2025 规）
        ch, pos = int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))
        if ch == 6 and 25500000 <= pos <= 34000000:
            continue
        pv = float(p[ix["Pvalue"]])
        if g not in best or pv < float(best[g][ix["Pvalue"]]):
            best[g] = p
print(f"eQTLGen 有 cis-eQTL 的免疫基因（MHC 已排除）: {len(best)}")

# 2) 结局 BBJ 抽这些 SNP（按 CHR+POS hg19 匹配）
target = {}  # (chr, pos) -> gene
for g, p in best.items():
    target[(int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]])))] = g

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
                                  "eaf": float(p[ix["AF_Allele2"]]), "p": float(p[ix["p.value"]])}
    return out

BASE = "02_Data/GWAS"
out_cc = extract_outcome(os.path.join(BASE, "hum0197.v3.BBJ.CC.v1.zip"),
                         "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz", target)
out_gc = extract_outcome(os.path.join(BASE, "hum0197.v3.BBJ.GC.v1.zip"),
                         "hum0197.v3.BBJ.GC.v1/GWASsummary_GaC_Japanese_SakaueKanai2020.auto.txt.gz", target)

# 3) Z->beta 转换 + 等位对齐 + Wald
results = []
for g, p in best.items():
    key = (int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]])))
    aA, oA = p[ix["AssessedAllele"]], p[ix["OtherAllele"]]
    zexp = float(p[ix["Zscore"]])
    nex = float(p[ix["NrSamples"]])
    for oname, out in (("CRC", out_cc), ("GC", out_gc)):
        o = out.get(key)
        if o is None:
            continue
        # 等位对齐：eQTL AssessedAllele vs BBJ effect(Allele2)
        if o["EA"] == aA:
            b_out = o["beta"]
        elif o["EA"] == oA:
            b_out = -o["beta"]
        else:
            continue
        maf = min(o["eaf"], 1 - o["eaf"])
        if maf <= 0:
            continue
        # β_exp = Z / sqrt(2*MAF*(1-MAF)*N)
        b_exp = zexp / sqrt(2 * maf * (1 - maf) * nex)
        b_mr = b_out / b_exp
        se_mr = abs(o["se"] / b_exp)
        pv = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
        results.append({"gene": g, "outcome": oname, "SNP": p[ix["SNP"]],
                        "Z_exp": zexp, "b_exp": b_exp, "b_out": o["beta"],
                        "beta_mr": b_mr, "se_mr": se_mr, "pval": pv,
                        "OR": 2.718281828459045 ** b_mr, "F": zexp ** 2})

# BH FDR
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
print(f"eQTL MR 完成：{len(results)} 条（基因×结局），FDR<0.05 显著 {n_sig} 条")
for r in sorted(results, key=lambda x: x["pval"])[:8]:
    print(f"{r['gene']:12s} {r['outcome']:4s} OR={r['OR']:.3f} p={r['pval']:.2e} FDR={r['fdr']:.3f}")
