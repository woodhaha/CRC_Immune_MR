#!/usr/bin/env python3
"""宿主菌群感应轴 24 基因 cis-eQTL -> CRC Wald-ratio MR（eQTLGen whole blood）。
结局：BBJ CC + BBJ META CC（均 hg19, effect allele=Allele2）。
输出：F:/Researching/CRC_Microbiota/03_Analysis/host_axis/host_axis_eqtl_mr.tsv
"""
import csv, gzip, zipfile, os
from math import sqrt
from scipy import stats

HOST_AXIS = ["FFAR2","FFAR3","HCAR2","NR1H4","GPBAR1","NR1I2","TLR2","TLR4","TLR5","TLR9",
             "OCLN","TJP1","CLDN1","CLDN2","CLDN4","NOD2","MYD88","NFKB1","AHR",
             "IL6","TNF","CXCL8","CDKN2A","REG4"]
OUT = "F:/Researching/CRC_Microbiota/03_Analysis/host_axis/host_axis_eqtl_mr.tsv"

# 1) eQTLGen 取宿主轴基因 top cis-eQTL（min Pvalue）
best = {}
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        g = p[ix["GeneSymbol"]]
        if g not in HOST_AXIS:
            continue
        ch, pos = int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))
        if ch == 6 and 25500000 <= pos <= 34000000:  # MHC 排除
            continue
        pv = float(p[ix["Pvalue"]])
        if g not in best or pv < float(best[g][ix["Pvalue"]]):
            best[g] = p
print(f"eQTLGen 有 cis-eQTL 的宿主轴基因: {len(best)} / {len(HOST_AXIS)}")

# 2) 结局提取（BBJ CC + META CC）
target = {(int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))): g for g, p in best.items()}

def extract(zipf, inner, target):
    out = {}
    with zipfile.ZipFile(zipf) as z, gzip.open(z.open(inner), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        eaf_cols = ["AF_Allele2"] if "AF_Allele2" in ix else ["AF_Allele2_BBJ", "AF_Allele2_UKB", "AF_Allele2_FG"]
        for line in fh:
            p = line.rstrip("\n").split("\t")
            try:
                ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
            except (ValueError, IndexError):
                continue
            if (ch, pos) in target:
                eaf = None
                for ec in eaf_cols:
                    try:
                        v = float(p[ix[ec]])
                        eaf = v; break
                    except (ValueError, IndexError):
                        continue
                if eaf is None:
                    continue
                out[(ch, pos)] = {"EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
                                  "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
                                  "eaf": eaf, "p": float(p[ix["p.value"]])}
    return out

BASE = "02_Data/GWAS"
out_cc = extract(os.path.join(BASE, "hum0197.v3.BBJ.CC.v1.zip"),
                 "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz", target)
out_meta = extract(os.path.join(BASE, "hum0197.v3.META.CC.v1.zip"),
                   "hum0197.v3.META.CC.v1/GWASsummary_CRC_META_SakaueKanai2020.auto.txt.gz", target)

# 3) Wald ratio
results = []
for g, p in best.items():
    key = (int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]])))
    aA, oA = p[ix["AssessedAllele"]], p[ix["OtherAllele"]]
    zexp = float(p[ix["Zscore"]]); nex = float(p[ix["NrSamples"]])
    for oname, out in (("BBJ_CC", out_cc), ("BBJ_META", out_meta)):
        o = out.get(key)
        if o is None:
            continue
        if o["EA"] == aA:
            b_out = o["beta"]
        elif o["EA"] == oA:
            b_out = -o["beta"]
        else:
            continue
        maf = min(o["eaf"], 1 - o["eaf"])
        if maf <= 0:
            continue
        b_exp = zexp / sqrt(2 * maf * (1 - maf) * nex)
        b_mr = b_out / b_exp
        se_mr = abs(o["se"] / b_exp)
        pv = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
        results.append({"gene": g, "outcome": oname, "SNP": p[ix["SNP"]],
                        "Z_exp": zexp, "F": zexp ** 2,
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
for oname in ("BBJ_CC", "BBJ_META"):
    idx = [i for i, r in enumerate(results) if r["outcome"] == oname]
    ps = [results[i]["pval"] for i in idx]
    for i, a in zip(idx, bh(ps)):
        results[i]["fdr"] = a

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(results[0].keys()))
    w.writeheader(); w.writerows(results)

print(f"宿主轴 eQTL MR 完成：{len(results)} 条")
for r in sorted(results, key=lambda x: x["pval"]):
    if r["fdr"] < 0.05:
        print(f"  SIG {r['gene']:8s} {r['outcome']:9s} OR={r['OR']:.3f} p={r['pval']:.2e} FDR={r['fdr']:.3f} F={r['F']:.1f}")
print("F 统计（工具强度）范围:", min(r['F'] for r in results), "-", max(r['F'] for r in results))
print("写出:", OUT)
