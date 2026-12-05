#!/usr/bin/env python3
"""Stage 2 — 从 BBJ 结局 GWAS 流式抽取工具变量 SNP（不载全文件）。
instrument SNP 按 (CHR, POS) 匹配。effect allele = Allele2（已用 rs6983267 验证方向）。
输出 03_Analysis/data/outcome_{CC|GC}.tsv
"""
import gzip, io, sys, zipfile, csv, os
from pyliftover import LiftOver

BASE = os.path.join("02_Data", "GWAS")
INST = os.path.join("03_Analysis", "data", "immune_cis_pqtl_instruments.tsv")
CHAIN = os.path.join(BASE, "hg38ToHg19.over.chain.gz")

# 载入工具变量 (CHR, POS=hg38) -> liftover 到 hg19（BBJ Sakaue-Kanai 为 hg19）
lo = LiftOver(CHAIN)
keys = set()
failed = 0
with open(INST, encoding="utf-8") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        res = lo.convert_coordinate("chr" + str(int(row["CHR"])), int(row["BP"]))
        if res:
            keys.add((int(res[0][0].replace("chr", "")), res[0][1]))
        else:
            failed += 1
print(f"liftover hg38->hg19: {len(keys)} 个唯一 (CHR,pos)，失败 {failed}")

def extract(zipname, inner, out, keys):
    # inner 形如 ".../file.auto.txt.gz"
    with zipfile.ZipFile(zipname) as z, gzip.open(z.open(inner), "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        # 需要的列
        want = ["CHR", "POS", "SNPID", "Allele1", "Allele2", "AF_Allele2",
                "N", "BETA", "SE", "p.value"]
        col = {w: idx[w] for w in want}
        with open(out, "w", newline="", encoding="utf-8") as o:
            w = csv.writer(o, delimiter="\t")
            w.writerow(["SNP", "CHR", "POS", "effect_allele", "other_allele",
                        "eaf", "samplesize", "beta", "se", "pval"])
            hits = 0
            for line in fh:
                p = line.rstrip("\n").split("\t")
                try:
                    chr_ = int(float(p[col["CHR"]]))
                    pos_ = int(float(p[col["POS"]]))
                except ValueError:
                    continue  # 跳过 X/Y/MT/NA 等非数字染色体行
                if (chr_, pos_) in keys:
                    # effect_allele = Allele2
                    w.writerow([p[col["SNPID"]], p[col["CHR"]], p[col["POS"]],
                                p[col["Allele2"]], p[col["Allele1"]],
                                p[col["AF_Allele2"]], p[col["N"]],
                                p[col["BETA"]], p[col["SE"]], p[col["p.value"]]])
                    hits += 1
            print(f"{os.path.basename(out)}: 命中 {hits}/{len(keys)} 个工具变量 SNP")

# CRC (CC)
extract(os.path.join(BASE, "hum0197.v3.BBJ.CC.v1.zip"),
        "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz",
        os.path.join("03_Analysis", "data", "outcome_CC.tsv"), keys)
# 胃 (GC)
extract(os.path.join(BASE, "hum0197.v3.BBJ.GC.v1.zip"),
        "hum0197.v3.BBJ.GC.v1/GWASsummary_GaC_Japanese_SakaueKanai2020.auto.txt.gz",
        os.path.join("03_Analysis", "data", "outcome_GC.tsv"), keys)
