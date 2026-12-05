#!/usr/bin/env python3
"""提取 GPBAR1(TGR5) eQTL + BBJ CC 区域，供 coloc 用。
输出 coloc_input.tsv: snp, pos, eqtl_beta, eqtl_se, eqtl_maf, eqtl_N, gwas_beta, gwas_se, gwas_maf
"""
import gzip, zipfile, csv
from math import sqrt

OUT = "F:/Researching/CRC_Microbiota/03_Analysis/host_axis/coloc_input.tsv"

# 1) GPBAR1 cis-eQTL（全部显著）
eqtl = {}
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t"); ix = {c:i for i,c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["GeneSymbol"]] != "GPBAR1": continue
        pos = int(float(p[ix["SNPPos"]]))
        eqtl[p[ix["SNP"]]] = {"chr": int(p[ix["SNPChr"]]), "pos": pos,
                              "aA": p[ix["AssessedAllele"]], "oA": p[ix["OtherAllele"]],
                              "Z": float(p[ix["Zscore"]]), "N": float(p[ix["NrSamples"]])}
print(f"GPBAR1 cis-eQTL 数: {len(eqtl)}")
ch = list(eqtl.values())[0]["chr"]
lo = min(v["pos"] for v in eqtl.values()) - 500000
hi = max(v["pos"] for v in eqtl.values()) + 500000
print(f"区域: chr{ch}:{lo}-{hi}")

# 2) BBJ CC 区域（所有 SNP）
bbj = {}
with zipfile.ZipFile("02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip") as z, \
     gzip.open(z.open("hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t"); ix = {c:i for i,c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
        except (ValueError, IndexError): continue
        if c == ch and lo <= pos <= hi:
            bbj[p[ix["SNPID"]]] = {"pos": pos, "EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
                                   "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
                                   "maf": float(p[ix["AF_Allele2"]])}
print(f"BBJ 区域 SNP 数: {len(bbj)}")

# 3) 合并 + Z->beta 转换
rows = []
for snp, e in eqtl.items():
    g = bbj.get(snp)
    if g is None: continue
    maf = min(g["maf"], 1-g["maf"])
    if maf <= 0: continue
    if g["EA"] == e["aA"]:
        gbeta = g["beta"]
    elif g["EA"] == e["oA"]:
        gbeta = -g["beta"]
    else:
        continue
    # eQTL beta = Z / sqrt(2*MAF*(1-MAF)*N); se = 1/sqrt(2*MAF*(1-MAF)*N)
    denom = sqrt(2*maf*(1-maf)*e["N"])
    rows.append({"snp": snp, "pos": e["pos"],
                 "eqtl_beta": e["Z"]/denom, "eqtl_se": 1/denom, "eqtl_maf": maf, "eqtl_N": e["N"],
                 "gwas_beta": gbeta, "gwas_se": g["se"], "gwas_maf": maf})
print(f"合并 SNP 数（eQTL ∩ BBJ）: {len(rows)}")

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print("写出:", OUT)
