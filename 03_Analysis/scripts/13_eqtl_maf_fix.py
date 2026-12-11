#!/usr/bin/env python3
"""eQTL MAF 敏感性修正：eQTLGen 是欧洲队列，Z->beta 转换应用欧洲 MAF（非 BBJ 东亚 MAF）
用 META 文件 AF_Allele2_UKB（欧洲）重算 SERPING1 eQTL OR
"""
import csv, gzip, zipfile, math
from scipy import stats

# 1) eQTLGen SERPING1 顶 cis-eQTL
serp_eqtl = None
with gzip.open("02_Data/eQTL/eqtlgen_cis_signif.txt.gz", "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    eix = {c: i for i, c in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[eix["GeneSymbol"]] == "SERPING1":
            if serp_eqtl is None or float(p[eix["Pvalue"]]) < float(serp_eqtl[eix["Pvalue"]]):
                serp_eqtl = p
ch = int(serp_eqtl[eix["SNPChr"]]); pos = int(float(serp_eqtl[eix["SNPPos"]]))
snp, zscore, nex = serp_eqtl[eix["SNP"]], float(serp_eqtl[eix["Zscore"]]), float(serp_eqtl[eix["NrSamples"]])
aA, oA = serp_eqtl[eix["AssessedAllele"]], serp_eqtl[eix["OtherAllele"]]
print(f"SERPING1 eQTL lead: {snp} chr{ch}:{pos} Z={zscore:.1f} N={nex:.0f} EA={aA}")

# 2) 欧洲 MAF（META AF_Allele2_UKB）+ BBJ CRC beta/se
eur_af = None; bbj = None
with zipfile.ZipFile("02_Data/GWAS/hum0197.v3.META.CC.v1.zip") as zf, \
     gzip.open(zf.open("hum0197.v3.META.CC.v1/GWASsummary_CRC_META_SakaueKanai2020.auto.txt.gz"), "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    mix = {c: i for i, c in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(float(p[mix["CHR"]])); pp = int(float(p[mix["POS"]]))
        except (ValueError, IndexError):
            continue
        if c == ch and pp == pos:
            if p[mix["AF_Allele2_UKB"]] != "NA":
                eur_af = float(p[mix["AF_Allele2_UKB"]])
            break
with zipfile.ZipFile("02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip") as zf, \
     gzip.open(zf.open("hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"), "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    bix = {c: i for i, c in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(float(p[bix["CHR"]])); pp = int(float(p[bix["POS"]]))
        except (ValueError, IndexError):
            continue
        if c == ch and pp == pos:
            bbj = p
            break
print(f"欧洲 MAF(UKB) = {eur_af} | BBJ 东亚 MAF = {bbj[bix['AF_Allele2']]}")

# 3) 两种 MAF 下的 OR
def or_from_maf(maf):
    global zscore
    b_exp = zscore / math.sqrt(2 * maf * (1 - maf) * nex)
    EA, OA = bbj[bix["Allele2"]], bbj[bix["Allele1"]]
    b_out = float(bbj[bix["BETA"]])
    if EA == aA:
        pass
    elif EA == oA:
        b_out = -b_out
    else:
        return None
    se_out = float(bbj[bix["SE"]])
    b_mr = b_out / b_exp
    # full delta-method SE (含暴露不确定项 se_exp/b_exp=1/Z)，与 04_/77_ 同口径
    se_mr = abs(se_out / b_exp) if b_out == 0 else abs(b_mr) * math.sqrt((se_out / b_out) ** 2 + (1.0 / zscore) ** 2)
    pv = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
    return math.exp(b_mr), math.exp(b_mr - 1.96 * se_mr), math.exp(b_mr + 1.96 * se_mr), pv

bbj_maf = float(bbj[bix["AF_Allele2"]])
or_eas = or_from_maf(min(bbj_maf, 1 - bbj_maf))
or_eur = or_from_maf(min(eur_af, 1 - eur_af))
print(f"东亚 MAF({bbj_maf:.3f}) -> OR={or_eas[0]:.3f} 95%CI {or_eas[1]:.3f}-{or_eas[2]:.3f} p={or_eas[3]:.2e}")
print(f"欧洲 MAF({eur_af:.3f}) -> OR={or_eur[0]:.3f} 95%CI {or_eur[1]:.3f}-{or_eur[2]:.3f} p={or_eur[3]:.2e}  <-- 正确")
