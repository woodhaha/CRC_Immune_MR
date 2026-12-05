#!/usr/bin/env python3
"""SERPING1 -> CRC coloc 数据准备
pQTL：CKB seq.13710.6 = GCST90720170（hg38, effect_allele=EA）
结局：BBJ CRC（hg19, effect_allele=Allele2）
流程：流式抽 chr11:56.8-58.7Mb 两区域 -> liftover pQTL hg38->hg19 -> (CHR,POS) 匹配 + 等位对齐
输出：03_Analysis/data/coloc_serping1.tsv
"""
import gzip, zipfile, csv, urllib.request, re, os
from pyliftover import LiftOver

PQL_FILE = os.path.join("02_Data", "pQTL", "SERPING1_pqtl.tsv.gz")
BBJ_ZIP = os.path.join("02_Data", "GWAS", "hum0197.v3.BBJ.CC.v1.zip")
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
CHAIN = os.path.join("02_Data", "GWAS", "hg38ToHg19.over.chain.gz")
LO, HI = 56_800_000, 58_700_000  # SERPING1 区域 ±~900kb
OUT = os.path.join("03_Analysis", "data", "coloc_serping1.tsv")
lo = LiftOver(CHAIN)

# 1) pQTL 区域（hg38）本地抽取 + liftover
pqtl = {}  # (chr, pos_hg19) -> dict
with gzip.open(PQL_FILE, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) < len(hdr):
            continue
        ch, pos = p[ix["chromosome"]], int(float(p[ix["base_pair_location"]]))
        if ch != "11" or not (LO <= pos <= HI):
            continue
        r = lo.convert_coordinate("chr11", pos)
        if not r:
            continue
        pqtl[(11, r[0][1])] = {
            "EA": p[ix["effect_allele"]], "OA": p[ix["other_allele"]],
            "beta": float(p[ix["beta"]]), "se": float(p[ix["standard_error"]]),
            "eaf": float(p[ix["effect_allele_frequency"]]),
            "pval": float(p[ix["p_value"]]),
        }
print(f"pQTL 区域 SNP（liftover 后）: {len(pqtl)}")

# 2) BBJ CRC 区域（hg19）流式抽取
bbj = {}
with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_INNER), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
        except (ValueError, IndexError):
            continue
        if ch != 11 or not (LO <= pos <= HI):
            continue
        bbj[(ch, pos)] = {
            "EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
            "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
            "eaf": float(p[ix["AF_Allele2"]]), "pval": float(p[ix["p.value"]]),
        }
print(f"BBJ CRC 区域 SNP: {len(bbj)}")

# 3) 匹配 + 等位对齐
rows = []
for key, a in pqtl.items():
    b = bbj.get(key)
    if b is None:
        continue
    if a["EA"] == b["EA"]:
        b_beta = b["beta"]
    elif a["EA"] == b["OA"]:
        b_beta = -b["beta"]
    else:
        continue  # 多等位/链不明确
    rows.append((key[0], key[1], a["EA"], a["beta"], a["se"], a["eaf"], b_beta, b["se"], b["eaf"], a["pval"], b["pval"]))

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["CHR", "POS", "EA", "beta_pqtl", "se_pqtl", "eaf_pqtl",
                "beta_crc", "se_crc", "eaf_crc", "p_pqtl", "p_crc"])
    w.writerows(rows)
print(f"匹配 SNP 数（coloc 输入）: {len(rows)}")
