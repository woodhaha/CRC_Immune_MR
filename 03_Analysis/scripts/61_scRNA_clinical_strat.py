#!/usr/bin/env python3
"""GSE178341 单细胞 SERPING1 × 临床分层（东亚 SC3，370,115 细胞）。

盘上已有但从未用过的资产：GSE178341_metatables.csv.gz 给每个细胞挂了
SPECIMEN_TYPE(T/N)、MMRStatus(MMRp/MMRd)、TissueSiteSimple(left/right)、Sex、
TumorStage；cluster.csv.gz 挂了 clMidwayPr 大类。
表达表 gse178341_serping1_cells.tsv 只存 SERPING1 非零细胞（15_ 从 CSR 抽非零项），
所以「细胞不在表里」= 0 UMI，不是缺失。

两个输出，全部数值列，字符串列不许出现 "a vs b"：
  gse178341_serping1_groups.tsv     每层每组：n_cells / n_pos / pct_pos / mean+median UMI(阳性内)
  gse178341_serping1_contrasts.tsv   每对比：计数 + Fisher OR/P + 阳性内 UMI 的 Mann-Whitney P
  gse178341_serping1_composition.tsv MMRp/MMRd 两组各自的细胞组成占比

细胞是统计单位 → 370k 细胞下的 P 值是伪重复产物，只用于排序描述。
正文口径必须写 "cell-level, non-independence not modelled"。ponytail: 不假装患者级推断。
"""
import gzip, csv
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact

DATA, GEO = "03_Analysis/data/", "02_Data/GEO/"

expr = {}
for line in open(DATA + "gse178341_serping1_cells.tsv"):
    c, v = line.rstrip("\n").split("\t")
    if c != "cellID":
        expr[c] = float(v)

comp = {}
with gzip.open(GEO + "GSE178341_cluster.csv.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
    ic, it = hdr.index("sampleID"), hdr.index("clMidwayPr")
    for line in fh:
        pp = line.rstrip("\n").split(",")
        if len(pp) > it:
            comp[pp[ic]] = pp[it]

KEEP = ["SPECIMEN_TYPE", "MMRStatus", "TissueSiteSimple", "Sex", "TumorStage"]
clin = {}
with gzip.open(GEO + "GSE178341_metatables.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        cid = r["cellID"]
        if cid not in clin:
            clin[cid] = {k: (r.get(k) or "").strip() for k in KEEP}

cells = sorted(set(comp) & set(clin))
print("cells: cluster=%d metatable=%d expr-positive=%d joined=%d"
      % (len(comp), len(clin), len(expr), len(cells)))

# ---- 分组：全局分层 + 「限定在某细胞大类内」的分层（控组成混杂） --------
groups = {}


def add(stratum, level, ids):
    groups[(stratum, level)] = ids


for k in KEEP:
    buckets = {}
    for c in cells:
        v = clin[c][k]
        if v and v.lower() not in ("not entered", "not entered (mx)", "unknown", "na", "n/a", "--"):
            buckets.setdefault(v, []).append(c)
    for lvl, ids in buckets.items():
        add(k, lvl, ids)

COMPARTMENTS = ("Epi", "Macro", "Fibro", "Endo")
for cn in COMPARTMENTS:
    for lvl in ("MMRp", "MMRd"):
        add("MMR within " + cn, lvl,
            [c for c in cells if comp[c] == cn and clin[c]["MMRStatus"] == lvl])

# ---- 组级表 --------------------------------------------------------------
grows = []
for (stratum, level), ids in sorted(groups.items()):
    v = np.array([expr.get(c, 0.0) for c in ids])
    pos = v > 0
    grows.append(dict(stratum=stratum, level=level, n_cells=len(v), n_pos=int(pos.sum()),
                      pct_pos=round(100.0 * pos.mean(), 3),
                      mean_umi_pos=round(float(v[pos].mean()), 4) if pos.any() else "",
                      median_umi_pos=round(float(np.median(v[pos])), 4) if pos.any() else "",
                      mean_umi_all=round(float(v.mean()), 4)))

# ---- 对比表（只在两层都有足量细胞时做）----------------------------------
PAIRS = [("SPECIMEN_TYPE", "T", "N"), ("MMRStatus", "MMRp", "MMRd"),
         ("TissueSiteSimple", "left", "right"), ("Sex", "M", "F")]
for cn in COMPARTMENTS:
    PAIRS.append(("MMR within " + cn, "MMRp", "MMRd"))

crows = []
for stratum, l1, l2 in PAIRS:
    if (stratum, l1) not in groups or (stratum, l2) not in groups:
        continue
    v1 = np.array([expr.get(c, 0.0) for c in groups[(stratum, l1)]])
    v2 = np.array([expr.get(c, 0.0) for c in groups[(stratum, l2)]])
    a, b = int((v1 > 0).sum()), int((v2 > 0).sum())
    or_, p_f = fisher_exact([[a, len(v1) - a], [b, len(v2) - b]])
    p_w = float(mannwhitneyu(v1[v1 > 0], v2[v2 > 0], alternative="two-sided").pvalue) \
        if a and b else ""
    crows.append(dict(stratum=stratum, l1=l1, l2=l2, n1=len(v1), n2=len(v2),
                      pos1=a, pos2=b, pct1=round(100.0 * a / len(v1), 3),
                      pct2=round(100.0 * b / len(v2), 3),
                      fisher_or=round(float(or_), 4), p_fisher="%.4g" % p_f,
                      mean_umi1=round(float(v1[v1 > 0].mean()), 4) if a else "",
                      mean_umi2=round(float(v2[v2 > 0].mean()), 4) if b else "",
                      p_mwu_umi="%.4g" % p_w if p_w != "" else ""))

# ---- 细胞组成（解释为什么粗对比会被混杂掉）------------------------------
comp_rows = []
for lvl in ("MMRp", "MMRd"):
    pool = groups[("MMRStatus", lvl)]
    cnt = {}
    for c in pool:
        cnt[comp[c]] = cnt.get(comp[c], 0) + 1
    for cn in sorted(cnt, key=cnt.get, reverse=True):
        comp_rows.append(dict(mmr=lvl, compartment=cn, n_cells=cnt[cn],
                              pct_of_pool=round(100.0 * cnt[cn] / len(pool), 3)))

for fn, rows in [("gse178341_serping1_groups.tsv", grows),
                 ("gse178341_serping1_contrasts.tsv", crows),
                 ("gse178341_serping1_composition.tsv", comp_rows)]:
    with open(DATA + fn, "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("wrote %s (%d rows)" % (fn, len(rows)))

print("\n-- positivity % (l1 vs l2) --")
for r in crows:
    print("  %-20s %-16s %6.2f vs %6.2f  OR=%.3f P=%-9s MWU-P=%s"
          % (r["stratum"], r["l1"] + " vs " + r["l2"], r["pct1"], r["pct2"],
             r["fisher_or"], r["p_fisher"], r["p_mwu_umi"]))
