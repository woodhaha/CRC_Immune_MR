#!/usr/bin/env python3
"""eQTL 层基因计数复核（零依赖，纯 stdlib）。

为什么存在：正文 Methods/Results 写「1,231 immune genes after MHC exclusion, of which 925
yielded valid estimates」和「MHC exclusion ... 44 eQTL genes」，但 03_Analysis 里没有 eQTL
工具清单落盘，这两个数当时无法复算。本脚本直接从 eQTLGen cis_signif 原始文件重数。
用法：python 48_eqtl_gene_recount.py 02_Data/eQTL/eqtlgen_cis_signif.txt.gz
"""
import csv
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
IMMUNE = DATA / "immune_genes.tsv"
MHC = (6, 25_500_000, 34_000_000)          # chr6:25.5-34.0 Mb，与正文一致

immune = set()
with open(IMMUNE, encoding="utf-8") as fh:
    for line in fh:
        g = line.strip().split("\t")[0]
        if g and not g.startswith("#"):
            immune.add(g)
print(f"免疫基因集: {len(immune)}")

path = sys.argv[1] if len(sys.argv) > 1 else "02_Data/eQTL/eqtlgen_cis_signif.txt.gz"
with_cis = {}
n = 0
with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        n += 1
        p = line.rstrip("\n").split("\t")
        g = p[ix["GeneSymbol"]]
        if g not in immune:
            continue
        try:
            key = (int(p[ix["GeneChr"]]), int(p[ix["GenePos"]]))
        except ValueError:
            key = None
        rec = with_cis.setdefault(g, {"n": 0, "mhc": key and MHC[0] == key[0] and MHC[1] <= key[1] <= MHC[2]})
        rec["n"] += 1

mhc_genes = sorted(g for g, r in with_cis.items() if r["mhc"])
kept = sorted(g for g, r in with_cis.items() if not r["mhc"])
print(f"cis_signif 行数: {n:,}")
print(f"免疫基因中有显著 cis-eQTL 的: {len(with_cis)}")
print(f"  其中落在 MHC 区(chr6:25.5-34Mb): {len(mhc_genes)}  <- 正文称 44")
print(f"  MHC 排除后剩: {len(kept)}  <- 正文称 1,231")
print("  MHC 内免疫基因:", ", ".join(mhc_genes[:50]))
with open(DATA / "eqtl_immune_gene_counts.tsv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["gene", "cis_associations", "in_MHC_excluded"])
    for g, r in sorted(with_cis.items()):
        w.writerow([g, r["n"], int(bool(r["mhc"]))])
print(f"-> {DATA / 'eqtl_immune_gene_counts.tsv'}")
