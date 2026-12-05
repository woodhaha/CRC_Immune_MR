#!/usr/bin/env python3
"""SERPING1 cis-pQTL 独立信号分析（距离近似 LD 聚类）。

评估：CKB 东亚 SERPING1 到底有多少个独立 cis-pQTL 工具变量，
能否做多工具 IVW / MR-Egger（而非单工具 Wald ratio）。
"""
import gzip, sys

PQ = "02_Data/pQTL/SERPING1_pqtl.tsv.gz"
CIS = (11, 56_000_000, 59_000_000)  # SERPING1 chr11:57.3Mb ± ~1.5Mb

rows = []
with gzip.open(PQ, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        ch = p[ix["chromosome"]]; pos = int(p[ix["base_pair_location"]])
        pv = float(p[ix["p_value"]])
        if ch != "11" or not (CIS[1] <= pos <= CIS[2]):
            continue
        if pv >= 5e-6:   # 放宽到 5e-6 以捕获次强信号
            continue
        rows.append((pos, pv, p[ix["variant_id"]], float(p[ix["beta"]]),
                     float(p[ix["standard_error"]]), float(p[ix["effect_allele_frequency"]]),
                     p[ix["effect_allele"]], p[ix["other_allele"]]))

rows.sort(key=lambda r: r[1])  # 按 p 升序
print(f"cis (chr11:56-59Mb) P<5e-6 变异数: {len(rows)}")

for dist_kb in (250, 500, 1000):
    sig = []
    for r in rows:
        if not any(abs(r[0] - s[0]) < dist_kb*1000 for s in sig):
            sig.append(r)
    print(f"\n=== 距离聚类 >{dist_kb}kb 独立信号: {len(sig)} 个 ===")
    for i, (pos, pv, vid, b, se, eaf, ea, oa) in enumerate(sig, 1):
        print(f"  [{i}] rs{vid}  chr11:{pos:,}  p={pv:.2e}  beta={b:.4f}  se={se:.4f}  EAF={eaf:.3f}  F={(b/se)**2:.0f}")
