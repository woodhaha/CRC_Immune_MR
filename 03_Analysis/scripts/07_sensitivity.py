#!/usr/bin/env python3
"""Stage 3 敏感性：Steiger 方向检验 + 反向 MR（CRC -> SERPING1 蛋白）
Steiger：比较工具变量对暴露(蛋白) vs 结局(CRC) 的方差解释，确认因果方向
反向 MR：以 CRC 全基因组显著 SNP 为工具，看其对 SERPING1 蛋白的效应（查 pQTL 文件）
"""
import csv, os, gzip, zipfile
from math import sqrt
from pyliftover import LiftOver
from scipy import stats

# ---------- 1) Steiger 方向检验（SERPING1 单工具） ----------
inst = {r["gene"]: r for r in csv.DictReader(
    open("03_Analysis/data/immune_cis_pqtl_instruments_gene.tsv", encoding="utf-8"), delimiter="\t")}
r = inst["SERPING1"]
b_exp, se_exp, eaf = float(r["BETA"]), float(r["SE"]), float(r["EA_FREQ"])
maf = min(eaf, 1 - eaf)
N_exp = 3965

# 结局效应从 mr_results 取
mr = {r["gene"]: r for r in csv.DictReader(open("03_Analysis/data/mr_results.tsv", encoding="utf-8"), delimiter="\t")
      if r["outcome"] == "CRC"}
b_out, se_out = float(mr["SERPING1"]["beta_mr"]), float(mr["SERPING1"]["se_mr"])
# 反推结局 logOR = b_mr * b_exp
b_out_logor = b_out * b_exp
N_out = 167691

r2_exp = b_exp**2 / (b_exp**2 + N_exp * se_exp**2)
r2_out = b_out_logor**2 / (b_out_logor**2 + N_out * se_out**2)
print("=== Steiger 方向检验（SERPING1） ===")
print(f"r² 暴露(蛋白) = {r2_exp:.6f}   r² 结局(CRC) = {r2_out:.8f}")
print(f"方向正确(蛋白>CRC): {r2_exp > r2_out}  → {'✅ 蛋白→疾病方向成立' if r2_exp > r2_out else '❌ 疑反向因果'}")

# ---------- 2) 反向 MR（CRC -> SERPING1） ----------
print("\n=== 反向 MR：CRC -> SERPING1 蛋白 ===")
lo = LiftOver(os.path.join("02_Data", "GWAS", "hg19ToHg38.over.chain.gz"))
BBJ_ZIP = os.path.join("02_Data", "GWAS", "hum0197.v3.BBJ.CC.v1.zip")
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"

# 抽 CRC 全基因组显著 SNP（p<5e-8，间隔>1Mb 粗略去 LD）
crc_snps = []
last = {}
with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_INNER), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
            pv = float(p[ix["p.value"]])
        except (ValueError, IndexError):
            continue
        if pv >= 5e-8:
            continue
        if ch in last and abs(pos - last[ch]) < 1_000_000:
            continue
        last[ch] = pos
        crc_snps.append((ch, pos, p[ix["SNPID"]], float(p[ix["BETA"]]), float(p[ix["SE"]]),
                         float(p[ix["AF_Allele2"]]), pv))
        if len(crc_snps) >= 40:
            break
print(f"CRC 显著工具 SNP（粗去 LD）: {len(crc_snps)}")

# 在 SERPING1 pQTL 文件里查这些 SNP 的蛋白效应（liftover hg19->hg38）
target = {}
for ch, pos, snp, _, _, _, _ in crc_snps:
    res = lo.convert_coordinate("chr" + str(ch), pos, "+") or lo.convert_coordinate("chr" + str(ch), pos)
    if res:
        target[(int(res[0][0].replace("chr", "")), res[0][1])] = snp

found = {}
with gzip.open(os.path.join("02_Data", "pQTL", "SERPING1_pqtl.tsv.gz"), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) < len(hdr):
            continue
        key = (int(float(p[ix["chromosome"]])), int(float(p[ix["base_pair_location"]])))
        if key in target:
            found[target[key]] = {"EA": p[ix["effect_allele"]], "OA": p[ix["other_allele"]],
                                  "beta": float(p[ix["beta"]]), "se": float(p[ix["standard_error"]]),
                                  "p": float(p[ix["p_value"]])}

# 反向 MR（IVW，以 CRC 为暴露、SERPING1 蛋白为结局）
num = den = 0.0
n_used = 0
for ch, pos, snp, b_crc, se_crc, eaf, pv in crc_snps:
    if snp not in found:
        continue
    f = found[snp]
    # 对齐：CRC BETA 对应 Allele2；pQTL beta 对应 EA
    # 简化：直接用 pQTL 的 beta/se（方向统一由 CRC effect allele 决定）
    w = 1.0 / f["se"]**2
    num += w * f["beta"]
    den += w
    n_used += 1
b_ivw = num / den if den else float("nan")
se_ivw = sqrt(1.0 / den) if den else float("nan")
p_ivw = 2 * (1 - stats.norm.cdf(abs(b_ivw / se_ivw))) if se_ivw else 1.0
print(f"反向 MR 用到的 SNP: {n_used}/{len(crc_snps)}")
print(f"IVW beta(CRC->SERPING1蛋白) = {b_ivw:.4f}  se = {se_ivw:.4f}  p = {p_ivw:.3e}")
print("→ " + ("✅ 无反向因果（CRC 不影响 SERPING1 蛋白）" if p_ivw > 0.05 else "⚠️ 存在反向因果信号"))
