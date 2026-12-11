#!/usr/bin/env python3
"""TGR5(GPBAR1) eQTLGen x BBJ_META CC coloc 输入提取（27 的 META 版）。
27 只做了 BBJ EAS（Wald p=0.13 病轴无力）；MR 显著信号在 META（EUR 主导，与 eQTLGen 祖辈匹配）。
MAF 用 AF_Allele2_UKB（EUR）优先，缺则 BBJ。输出 coloc_input_meta.tsv + 区域 SNP 统计。
"""
import gzip, zipfile, csv
from math import sqrt

OUT = "F:/Researching/CRC_Microbiota/03_Analysis/host_axis/coloc_input_meta.tsv"
EQTL = "02_Data/eQTL/eqtlgen_cis_signif.txt.gz"
META = "02_Data/GWAS/hum0197.v3.META.CC.v1.zip"
INNER = "hum0197.v3.META.CC.v1/GWASsummary_CRC_META_SakaueKanai2020.auto.txt.gz"

# 1) GPBAR1 cis-eQTL（仅 chr2，排除 MHC trans 条目）
eqtl = {}
with gzip.open(EQTL, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["GeneSymbol"]] != "GPBAR1": continue
        ch = int(p[ix["SNPChr"]])
        if ch != 2: continue
        pos = int(float(p[ix["SNPPos"]]))
        eqtl[p[ix["SNP"]]] = {"pos": pos, "aA": p[ix["AssessedAllele"]], "oA": p[ix["OtherAllele"]],
                              "Z": float(p[ix["Zscore"]]), "N": float(p[ix["NrSamples"]])}
lo = min(v["pos"] for v in eqtl.values()) - 500000
hi = max(v["pos"] for v in eqtl.values()) + 500000
print(f"GPBAR1 chr2 cis-eQTL: {len(eqtl)}; 区域 chr2:{lo}-{hi}")

# 2) META 区域全部 SNP
meta = {}
with zipfile.ZipFile(META) as z, gzip.open(z.open(INNER), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(hdr)}
    print("META 列:", hdr)
    af_col = "AF_Allele2_UKB" if "AF_Allele2_UKB" in ix else "AF_Allele2"
    n_cols = [c for c in hdr if c.upper() in ("N", "NSAMPLE", "N_TOTAL")]
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
        except (ValueError, IndexError): continue
        if c == 2 and lo <= pos <= hi:
            try:
                af = float(p[ix[af_col]])
            except (ValueError, IndexError):
                try: af = float(p[ix["AF_Allele2_BBJ"]])
                except (ValueError, IndexError, KeyError): continue
            rec = {"pos": pos, "EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
                   "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]), "maf": min(af, 1 - af)}
            if n_cols:
                try: rec["N"] = float(p[ix[n_cols[0]]])
                except (ValueError, IndexError): pass
            meta[(pos, p[ix["Allele2"]], p[ix["Allele1"]])] = rec  # META 无 SNPID，按 pos+EA+OA 匹配
print(f"META 区域 SNP: {len(meta)}; AF 列={af_col}; N 列={n_cols}")

# 3) 合并 + Z->beta（与 27 同法）
rows = []
for snp, e in eqtl.items():
    g = meta.get((e["pos"], e["aA"], e["oA"])) or meta.get((e["pos"], e["oA"], e["aA"]))
    if g is None or g["maf"] <= 0: continue
    if g["EA"] == e["aA"]: gbeta = g["beta"]
    elif g["EA"] == e["oA"]: gbeta = -g["beta"]
    else: continue
    denom = sqrt(2 * g["maf"] * (1 - g["maf"]) * e["N"])
    rows.append({"snp": snp, "pos": e["pos"],
                 "eqtl_beta": e["Z"] / denom, "eqtl_se": 1 / denom,
                 "eqtl_maf": g["maf"], "eqtl_N": e["N"],
                 "gwas_beta": gbeta, "gwas_se": g["se"], "gwas_maf": g["maf"],
                 "gwas_N": g.get("N", "")})
rows.sort(key=lambda r: r["pos"])
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
ns = [r["gwas_N"] for r in rows if r["gwas_N"] != ""]
if ns: print(f"META per-SNP N: median={sorted(ns)[len(ns)//2]}")
print(f"合并 SNP: {len(rows)} -> {OUT}")
