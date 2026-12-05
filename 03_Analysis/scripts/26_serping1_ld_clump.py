#!/usr/bin/env python3
"""SERPING1 cis-pQTL 正式 LD 聚类（1000G EAS 参考）。

对比距离聚类的 6 个信号，用 1000G 东亚(504 样本)计算两两 r²，
输出 r²<0.1 的独立信号（真正的多工具 IV）。
"""
import gzip, os
import numpy as np
from pyliftover import LiftOver

PQ = "02_Data/pQTL/SERPING1_pqtl.tsv.gz"
VCF = "02_Data/GWAS/1kg_eas/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
PANEL = "02_Data/GWAS/1kg_eas/integrated_call_samples.panel"
CHAIN = "02_Data/GWAS/hg38ToHg19.over.chain.gz"
CIS = (11, 56_000_000, 59_000_000)
CLUMP_KB = 500
R2_THRESH = 0.1

# 1) 距离聚类得 6 个信号 + liftover
rows = []
with gzip.open(PQ, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["chromosome"]] != "11": continue
        pos = int(p[ix["base_pair_location"]])
        if not (CIS[1] <= pos <= CIS[2]): continue
        if float(p[ix["p_value"]]) >= 5e-6: continue
        rows.append({"pos": pos, "pv": float(p[ix["p_value"]]),
                     "ea": p[ix["effect_allele"]], "oa": p[ix["other_allele"]]})
rows.sort(key=lambda r: r["pv"])
sig = []
for r in rows:
    if not any(abs(r["pos"]-s["pos"]) < CLUMP_KB*1000 for s in sig):
        sig.append(r)

lo = LiftOver(CHAIN)
for r in sig:
    res = lo.convert_coordinate("chr11", r["pos"])
    r["hg19"] = res[0][1] if res else None
print(f"距离聚类信号: {len(sig)} 个")

# 2) EAS 样本 ID
eas_ids = set()
with open(PANEL) as f:
    next(f)
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[2] == "EAS":
            eas_ids.add(p[0])
print(f"EAS 样本: {len(eas_ids)} 个")

# 3) 流式读 VCF，匹配信号位置，提取 EAS GT dosage
target = {r["hg19"]: r for r in sig if r["hg19"]}
genos = {pos: [] for pos in target}
with gzip.open(VCF, "rt") as fh:
    hdr_cols = None
    for line in fh:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            hdr_cols = line.rstrip("\n").split("\t")
            sample_cols = hdr_cols[9:]
            eas_idx = [i for i, s in enumerate(sample_cols) if s in eas_ids]
            print(f"VCF 样本列: {len(sample_cols)}, 其中 EAS 列: {len(eas_idx)}")
            continue
        p = line.rstrip("\n").split("\t")
        pos = int(p[1])
        if pos in target:
            fmt = p[8].split(":")
            gt_i = fmt.index("GT")
            dos = []
            for i in eas_idx:
                gt = p[9+i].split(":")[gt_i]
                a = gt.split("|")[0] if "|" in gt else gt.split("/")[0]
                b = gt.split("|")[1] if "|" in gt else gt.split("/")[1]
                if a == "." or b == ".":
                    dos.append(np.nan)
                else:
                    dos.append(int(a) + int(b))
            genos[pos] = np.array(dos, dtype=float)
        # 全部目标都找到后提前退出
        if all(len(v) > 0 for v in genos.values()):
            break

print(f"VCF 匹配到: {sum(1 for v in genos.values() if len(v)>0)}/{len(target)} 个信号")

# 4) 两两 r²
matched = [target[p] for p in target if len(genos[p]) > 0]
pos_list = [r["hg19"] for r in matched]
print("\n=== 两两 LD (r², 1000G EAS) ===")
print(f"{'':>16}", *[f"{p:,}"[-12:] for p in pos_list], sep="  ")
r2mat = np.zeros((len(matched), len(matched)))
for i in range(len(matched)):
    for j in range(i+1, len(matched)):
        gi, gj = genos[pos_list[i]], genos[pos_list[j]]
        mask = ~np.isnan(gi) & ~np.isnan(gj)
        if mask.sum() < 30:
            r2 = np.nan
        else:
            r2 = np.corrcoef(gi[mask], gj[mask])[0,1]**2
        r2mat[i,j] = r2mat[j,i] = r2
        print(f"{pos_list[i]:>16,} vs {pos_list[j]:,}  r²={r2:.3f}")

# 5) 正式聚类（按 p 升序，r²<0.1 视为独立）
indep = []
for r in sorted(matched, key=lambda x: x["pv"]):
    if not any(abs(r2mat[pos_list.index(r["hg19"])][pos_list.index(s["hg19"])]) > R2_THRESH
               for s in indep):
        indep.append(r)
print(f"\n=== 正式 LD 聚类后独立信号 (r²<{R2_THRESH}): {len(indep)} 个 ===")
for r in indep:
    print(f"  chr11:{r['pos']:,} (hg19:{r['hg19']:,})  p={r['pv']:.2e}")
