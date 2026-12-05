#!/usr/bin/env python3
"""多 SNP IVW eQTL MR（升级单 SNP Wald）：每基因取多个独立 cis-eQTL（距离剪枝 >1Mb），IVW -> BBJ CC。
输出 host_axis_eqtl_ivw.tsv
"""
import gzip, zipfile, csv, os
from math import sqrt
from scipy import stats

HOST = ["FFAR2","FFAR3","HCAR2","NR1H4","GPBAR1","NR1I2","TLR2","TLR4","TLR5","TLR9",
        "OCLN","TJP1","CLDN1","CLDN2","CLDN4","NOD2","MYD88","NFKB1","AHR",
        "IL6","TNF","CXCL8","CDKN2A","REG4"]
OUT = "F:/Researching/CRC_Microbiota/03_Analysis/host_axis/host_axis_eqtl_ivw.tsv"

# 1) 每基因取 p<5e-8 的 cis-eQTL（按 p 排序 + 距离剪枝 >1Mb）
per_gene = {}
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t"); ix = {c:i for i,c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        g = p[ix["GeneSymbol"]]
        if g not in HOST: continue
        ch, pos = int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))
        if ch == 6 and 25500000 <= pos <= 34000000: continue  # MHC
        pv = float(p[ix["Pvalue"]])
        if pv >= 5e-8: continue
        per_gene.setdefault(g, []).append({
            "rsid": p[ix["SNP"]], "chr": ch, "pos": pos,
            "aA": p[ix["AssessedAllele"]], "oA": p[ix["OtherAllele"]],
            "Z": float(p[ix["Zscore"]]), "N": float(p[ix["NrSamples"]]), "p": pv})

def prune(snps, dist=1_000_000):
    snps = sorted(snps, key=lambda s: s["p"])
    kept = []
    for s in snps:
        if all(abs(s["pos"] - k["pos"]) > dist or s["chr"] != k["chr"] for k in kept):
            kept.append(s)
        if len(kept) >= 10: break
    return kept

# 2) BBJ CC 按 rsid 抽
rsids = {s["rsid"] for v in per_gene.values() for s in v}
bbj = {}
with zipfile.ZipFile("02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip") as z, \
     gzip.open(z.open("hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t"); ix = {c:i for i,c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        r = p[ix["SNPID"]]
        if r in rsids:
            bbj[r] = {"EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
                      "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
                      "eaf": float(p[ix["AF_Allele2"]])}

# 3) IVW per gene
results = []
for g, snps in per_gene.items():
    kept = prune(snps)
    vals = []  # (b_mr, se_mr)
    for s in kept:
        o = bbj.get(s["rsid"])
        if o is None: continue
        if o["EA"] == s["aA"]: b_out = o["beta"]
        elif o["EA"] == s["oA"]: b_out = -o["beta"]
        else: continue
        maf = min(o["eaf"], 1-o["eaf"])
        if maf <= 0: continue
        b_exp = s["Z"] / sqrt(2*maf*(1-maf)*s["N"])
        b_mr = b_out / b_exp; se_mr = abs(o["se"] / b_exp)
        vals.append((b_mr, se_mr))
    if len(vals) < 2:
        if len(vals) == 1:
            b, se = vals[0]
            pv = 2*(1-stats.norm.cdf(abs(b/se)))
            results.append({"gene": g, "n_snp": 1, "beta": b, "se": se, "pval": pv, "OR": 2.71828**b, "method":"Wald"})
        continue
    w = [1/(se**2) for _, se in vals]
    b_ivw = sum(wi*bi for wi,(bi,_) in zip(w,vals)) / sum(w)
    se_ivw = sqrt(1/sum(w))
    pv = 2*(1-stats.norm.cdf(abs(b_ivw/se_ivw)))
    results.append({"gene": g, "n_snp": len(vals), "beta": b_ivw, "se": se_ivw, "pval": pv, "OR": 2.71828**b_ivw, "method":"IVW"})

def bh(ps):
    n=len(ps); order=sorted(range(n),key=lambda i:ps[i]); adj=[1.0]*n
    for rk,i in enumerate(order,1): adj[i]=min(ps[i]*n/rk,1.0)
    for i in range(n-2,-1,-1): adj[order[i]]=min(adj[order[i]],adj[order[i+1]])
    return adj
ps=[r["pval"] for r in results]
for r,a in zip(results,bh(ps)): r["fdr"]=a

with open(OUT,"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,delimiter="\t",fieldnames=list(results[0].keys()))
    w.writeheader(); w.writerows(results)

print(f"IVW eQTL MR: {len(results)} 基因")
for r in sorted(results, key=lambda x:x["pval"]):
    flag="SIG" if r["fdr"]<0.05 else ("nom" if r["pval"]<0.05 else "")
    print(f"{flag:3s} {r['gene']:8s} n={r['n_snp']} OR={r['OR']:.3f} p={r['pval']:.2e} FDR={r['fdr']:.3f}")
