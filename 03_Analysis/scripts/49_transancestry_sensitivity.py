#!/usr/bin/env python3
"""SERPING1 跨族大样本结局敏感性（零依赖，纯 stdlib）。

为什么存在：审稿必问「为何只用 BBJ 8,305 例」。CEBP 已发表的东亚 CRP→CRC MR
(PMID 41236733) 用的是 23,572 例/48,700 对照，但该东亚分层 summary stats 未公开存档，
公开可得的最大 CRC 结局是 GWAS Catalog GCST90129505（254,791 人：东亚 69,175 + 欧洲 185,616，
GRCh37，31-GWAS 合并 meta）。本脚本把 46_multiv_repro 的 3 个 SERPING1 cis-pQTL 工具
对着这个合并 meta 重算一遍，与 BBJ(8,305) 和 BBJ+UKB+FinnGen META(14,886) 并列。
用法：python 49_transancestry_sensitivity.py
"""
import csv
import gzip
import math
import zipfile
from pathlib import Path

from pyliftover import LiftOver

ROOT = Path(__file__).resolve().parents[2]
PQ = ROOT / "02_Data/pQTL/SERPING1_pqtl.tsv.gz"
META_TSV = ROOT / "02_Data/GWAS/GCST90129505_buildGRCh37.tsv"
CHAIN = ROOT / "02_Data/GWAS/hg38ToHg19.over.chain.gz"
OUT = ROOT / "03_Analysis/data/serping1_transancestry_sensitivity.tsv"
CIS = (11, 56_000_000, 59_000_000)
CLUMP_KB = 500


def z2p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


# 1) 工具：与 46_multiv_repro 完全同一套（p<5e-6 + >500kb 距离聚类）
rows = []
with gzip.open(PQ, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["chromosome"]] != "11":
            continue
        pos = int(p[ix["base_pair_location"]])
        if not (CIS[1] <= pos <= CIS[2]):
            continue
        pv = float(p[ix["p_value"]])
        if pv >= 5e-6:
            continue
        rows.append({"pos": pos, "pv": pv, "beta": float(p[ix["beta"]]), "se": float(p[ix["standard_error"]]),
                     "ea": p[ix["effect_allele"]], "oa": p[ix["other_allele"]]})
rows.sort(key=lambda r: r["pv"])
sig = []
for r in rows:
    if not any(abs(r["pos"] - s["pos"]) < CLUMP_KB * 1000 for s in sig):
        sig.append(r)
lo = LiftOver(str(CHAIN))
for r in sig:
    res = lo.convert_coordinate("chr11", r["pos"])
    r["hg19"] = res[0][1] if res else None
print(f"候选工具 {len(sig)} 个，hg19 位置: {[r['hg19'] for r in sig]}")

# 2) 流式扫 GCST90129505，抓这些 hg19 位置
targets = {r["hg19"] for r in sig if r["hg19"]}
found = {}
with open(META_TSV, encoding="utf-8", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    low = [h.lower() for h in hdr]

    def col(*names):
        for n in names:
            if n in low:
                return low.index(n)
        return None

    c_pos = col("base_pair_location", "pos", "position", "bp")
    c_chr = col("chromosome", "chr", "chrom")
    c_ea = col("effect_allele", "a1", "effect_allele1")
    c_oa = col("other_allele", "a2", "effect_allele2")
    c_beta = col("beta", "effect_size")
    c_or = col("or_per_union", "odds_ratio", "or")
    c_se = col("standard_error", "se")
    c_p = col("p_value", "p")
    c_rs = col("rs_id", "variant_id", "snp_id")
    print("列映射:", dict(pos=c_pos, chr=c_chr, ea=c_ea, oa=c_oa, beta=c_beta, or_=c_or, se=c_se, p=c_p, rs=c_rs))
    if c_pos is None or (c_beta is None and c_or is None) or c_se is None:
        raise SystemExit("列名不认识，请对照文件头手工设置 col()")
    n = 0
    for line in fh:
        n += 1
        p = line.rstrip("\n").split("\t")
        try:
            if int(float(p[c_chr])) != 11:
                continue
            pos = int(float(p[c_pos]))
        except (ValueError, IndexError):
            continue
        if pos in targets:
            found[pos] = p
print(f"扫描 {n:,} 行，命中 {len(found)}/{len(targets)}")

# 3) 对齐 + Wald + IVW
ivs = []
for r in sig:
    o = found.get(r["hg19"])
    if o is None:
        print(f"  [缺失] chr11:{r['pos']:,} (hg19 {r['hg19']:,}) 不在 meta")
        continue
    ea_meta, oa_meta = o[c_ea], o[c_oa]
    if c_beta is not None:
        b_out, se_out = float(o[c_beta]), float(o[c_se])
        if ea_meta == r["oa"]:
            b_out = -b_out
        elif ea_meta != r["ea"]:
            print(f"  [等位不符] {r['pos']:,} pQTL {r['ea']}/{r['oa']} vs meta {ea_meta}/{oa_meta}")
            continue
    else:
        c_lo = col("or_lower95", "ci_lower")
        c_hi = col("or_upper95", "ci_upper")
        if c_lo is None or c_hi is None:
            raise SystemExit("文件只有 OR 但没有 95%CI 列，无法反解 SE，请手工指定")
        b_out = math.log(float(o[c_or]))
        se_out = (math.log(float(o[c_hi])) - math.log(float(o[c_lo]))) / (2 * 1.96)
        if oa_meta == r["ea"]:
            b_out = -b_out
    wr = b_out / r["beta"]
    se_wr = se_out / abs(r["beta"])
    ivs.append({"pos": r["pos"], "hg19": r["hg19"], "ea": r["ea"], "oa": r["oa"],
                "beta": r["beta"], "se": r["se"], "b_out": b_out, "se_out": se_out,
                "wr": wr, "se_wr": se_wr, "w": 1.0 / se_wr ** 2,
                "rsid": o[c_rs] if c_rs is not None else "", "p_meta": o[c_p] if c_p is not None else ""})
    print(f"  chr11:{r['pos']:,} {r['ea']}/{r['oa']} F={(r['beta']/r['se'])**2:.0f} "
          f"Wald_OR={math.exp(wr):.3f} ({math.exp(wr-1.96*se_wr):.3f}-{math.exp(wr+1.96*se_wr):.3f}) "
          f"p={z2p(wr/se_wr):.3g}")

if len(ivs) >= 2:
    W = sum(i["w"] for i in ivs)
    b = sum(i["w"] * i["wr"] for i in ivs) / W
    se = math.sqrt(1.0 / W)
    print(f"\nIVW ({len(ivs)} IV, GCST90129505 254,791 人): OR={math.exp(b):.3f} "
          f"({math.exp(b-1.96*se):.3f}-{math.exp(b+1.96*se):.3f}) p={z2p(b/se):.3g}")
print("\n对照：BBJ 东亚 8,305 例 → OR 1.101 (1.047-1.157) p=1.58e-4；"
      "BBJ+UKB+FinnGen META 14,886 例 → OR 1.047 (1.017-1.077) p=1.84e-3"
      "（full delta-method SE，2026-12-11 统一口径）")

with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["hg38_pos", "hg19_pos", "rsid_meta", "ea_pqtl", "oa_pqtl", "beta_exp", "se_exp", "F",
                "beta_meta", "se_meta", "p_meta", "wald_or", "wald_lo", "wald_hi", "wald_p"])
    for i in ivs:
        w.writerow([i["pos"], i["hg19"], i["rsid"], i["ea"], i["oa"], round(i["beta"], 6), round(i["se"], 6),
                    round((i["beta"] / i["se"]) ** 2, 1), round(i["b_out"], 6), round(i["se_out"], 6), i["p_meta"],
                    round(math.exp(i["wr"]), 4), round(math.exp(i["wr"] - 1.96 * i["se_wr"]), 4),
                    round(math.exp(i["wr"] + 1.96 * i["se_wr"]), 4), f"{z2p(i['wr']/i['se_wr']):.3e}"])
print("->", OUT)
