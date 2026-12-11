#!/usr/bin/env python3
"""全转录组 cis-eQTL -> CRC/GC Wald-ratio MR（全部基因，非仅免疫子集）。
暴露：eQTLGen 全基因 top cis-eQTL（min Pvalue，Z->beta 用欧洲 MAF）
结局：BBJ CRC + GC
流程同 08b，但去掉免疫基因过滤。
输出：03_Analysis/data/full_transcriptome_mr_results.tsv
"""
import csv, gzip, zipfile, os
from math import sqrt
from scipy import stats

# 1) eQTLGen 取每基因 top cis-eQTL（min Pvalue），MHC 排除（hg19 chr6:28.5-33.5Mb）
print("读 eQTLGen 全基因（流式）...")
best = {}
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        g = p[ix["GeneSymbol"]]
        ch, pos = int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))
        if ch == 6 and 28500000 <= pos <= 33500000:
            continue
        pv = float(p[ix["Pvalue"]])
        if g not in best or pv < float(best[g][ix["Pvalue"]]):
            best[g] = p
print(f"eQTLGen 全基因（MHC 排除）: {len(best)}")

target = {}
for g, p in best.items():
    target[(int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]])))] = g

# 2) BBJ 抽结局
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

# 3) META 抽欧洲 MAF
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
print("抽 BBJ 结局 + 欧洲 MAF ...")
out_cc = extract_outcome(os.path.join(BASE, "hum0197.v3.BBJ.CC.v1.zip"),
                         "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz", target)
out_gc = extract_outcome(os.path.join(BASE, "hum0197.v3.BBJ.GC.v1.zip"),
                         "hum0197.v3.BBJ.GC.v1/GWASsummary_GaC_Japanese_SakaueKanai2020.auto.txt.gz", target)
eur_maf = extract_eur_maf(os.path.join(BASE, "hum0197.v3.META.CC.v1.zip"),
                          "hum0197.v3.META.CC.v1/GWASsummary_CRC_META_SakaueKanai2020.auto.txt.gz", target)
print(f"BBJ CRC 命中 {len(out_cc)}, GC {len(out_gc)}, 欧洲 MAF {len(eur_maf)}")

# 4) Z->beta（欧洲 MAF）+ 等位对齐 + Wald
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
    b_exp = zexp / sqrt(2 * maf * (1 - maf) * nex)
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

with open("03_Analysis/data/full_transcriptome_mr_results.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(results[0].keys()))
    w.writeheader(); w.writerows(results)

print(f"\n=== 全转录组 eQTL MR 完成 ===")
for oname in ("CRC", "GC"):
    sub = [r for r in results if r["outcome"] == oname]
    n_bonf = sum(1 for r in sub if r["pval"] < 0.05/len(sub))
    n_fdr = sum(1 for r in sub if r["fdr"] < 0.05)
    print(f"{oname}: {len(sub)} 基因, Bonferroni {n_bonf}, FDR<0.05 {n_fdr}")
    for r in sorted(sub, key=lambda x: x["pval"])[:5]:
        print(f"  {r['gene']:14s} OR={r['OR']:.3f} P={r['pval']:.2e} FDR={r['fdr']:.3f}")
