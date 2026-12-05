#!/usr/bin/env python3
"""Stage 4 — 跨癌 pleiotropy：CRC vs 胃 共享/特异免疫基因 + 方向一致性
输入：mr_results.tsv（178 基因 × 2 结局）
输出：cross_cancer_summary.tsv（全基因两癌 beta + 特异/共享标注）+ 统计摘要
"""
import csv, math
from collections import defaultdict

rows = list(csv.DictReader(open("03_Analysis/data/mr_results.tsv", encoding="utf-8"), delimiter="\t"))
d = defaultdict(dict)
for r in rows:
    d[r["gene"]][r["outcome"]] = r

genes = sorted(d)
# 特异/共享判定（名义 p<0.05；FDR 用已有 fdr 列）
def sig(g, oc, thr="pval"):
    r = d[g].get(oc)
    return r is not None and float(r[thr]) < 0.05

crc_sig = {g for g in genes if sig(g, "CRC")}
gc_sig = {g for g in genes if sig(g, "GC")}
shared, crc_only, gc_only = crc_sig & gc_sig, crc_sig - gc_sig, gc_sig - crc_sig

# beta 相关 + 方向一致
pairs = [(float(d[g]["CRC"]["beta_mr"]), float(d[g]["GC"]["beta_mr"])) for g in genes
         if "CRC" in d[g] and "GC" in d[g]]
n = len(pairs)
mx = sum(x for x, _ in pairs) / n; my = sum(y for _, y in pairs) / n
cov = sum((x - mx) * (y - my) for x, y in pairs) / n
sx = math.sqrt(sum((x - mx) ** 2 for x, _ in pairs) / n)
sy = math.sqrt(sum((y - my) ** 2 for _, y in pairs) / n)
r = cov / (sx * sy) if sx * sy else 0.0
concord = sum(1 for x, y in pairs if x * y > 0)

# 写全基因两癌表
with open("03_Analysis/data/cross_cancer_summary.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gene", "CRC_beta", "CRC_p", "CRC_fdr", "GC_beta", "GC_p", "GC_fdr", "class"])
    for g in genes:
        c, gc = d[g].get("CRC"), d[g].get("GC")
        cls = "shared" if g in shared else ("CRC_specific" if g in crc_only else
                                            ("GC_specific" if g in gc_only else "ns"))
        w.writerow([g,
                    c["beta_mr"] if c else "", c["pval"] if c else "", c["fdr"] if c else "",
                    gc["beta_mr"] if gc else "", gc["pval"] if gc else "", gc["fdr"] if gc else "",
                    cls])

print("=== 跨癌 pleiotropy 摘要 ===")
print(f"分析基因数: {n}")
print(f"CRC 名义显著(p<0.05): {len(crc_sig)}  | 胃: {len(gc_sig)}")
print(f"共享(两癌都显著): {len(shared)}  {sorted(shared)}")
print(f"CRC 特异: {len(crc_only)}  | 胃 特异: {len(gc_only)}")
print(f"beta_mr 两癌 Pearson r = {r:.3f}")
print(f"方向一致率: {concord}/{n} = {concord/n:.1%}")
print(f"FDR 显著: CRC={sum(1 for g in genes if d[g].get('CRC') and float(d[g]['CRC']['fdr'])<0.05)} "
      f"胃={sum(1 for g in genes if d[g].get('GC') and float(d[g]['GC']['fdr'])<0.05)}")
print("写出: cross_cancer_summary.tsv")
