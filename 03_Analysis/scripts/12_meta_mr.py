#!/usr/bin/env python3
"""Stage 2c — 用跨人群 meta CRC GWAS(14,886例) 重跑 SERPING1 MR，强化疾病信号
META 列: v,CHR,POS,Allele1,Allele2,AF_Allele2_BBJ,AF_Allele2_UKB,AF_Allele2_FG,Direction,BETA,SE,p.value
effect allele = Allele2（rs6983267 已验证方向）
输出：03_Analysis/data/meta_mr_results.tsv
"""
import csv, gzip, zipfile, os
from math import sqrt
from scipy import stats
from pyliftover import LiftOver

lo = LiftOver(os.path.join("02_Data", "GWAS", "hg38ToHg19.over.chain.gz"))
ZIP = os.path.join("02_Data", "GWAS", "hum0197.v3.META.CC.v1.zip")
INNER = "hum0197.v3.META.CC.v1/GWASsummary_CRC_META_SakaueKanai2020.auto.txt.gz"

# 1) 工具变量（基因级，MHC 排除）+ liftover
inst = []
with open("03_Analysis/data/immune_cis_pqtl_instruments_gene.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["CHR"] == "6" and 25500000 <= int(float(r["BP"])) <= 34000000:
            continue
        res = lo.convert_coordinate("chr" + r["CHR"], int(r["BP"]))
        if res:
            inst.append((r["gene"], int(res[0][0].replace("chr", "")), res[0][1],
                         r["EA"], r["REF"], float(r["BETA"]), float(r["SE"])))
keys = set((c, p) for _, c, p, *_ in inst)

# 2) META 结局抽取
out = {}
with zipfile.ZipFile(ZIP) as z, gzip.open(z.open(INNER), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
        except (ValueError, IndexError):
            continue
        if (ch, pos) in keys:
            af = p[ix["AF_Allele2_BBJ"]]
            out[(ch, pos)] = {"EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
                              "eaf": float(af) if af != "NA" else 0.5,
                              "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
                              "p": float(p[ix["p.value"]])}
print(f"META 结局命中: {len(out)}/{len(keys)} 工具变量 SNP")

# 3) Wald MR
results = []
for gene, ch, pos, EA, REF, b_exp, se_exp in inst:
    o = out.get((ch, pos))
    if o is None:
        continue
    if o["EA"] == EA:
        b_out = o["beta"]
    elif o["EA"] == REF:
        b_out = -o["beta"]
    else:
        continue
    b_mr = b_out / b_exp
    # full delta-method SE (含暴露不确定项)，与 04_/77_ 同口径；b_out=0 时暴露项导数为 0，退化一阶
    se_mr = abs(o["se"] / b_exp) if b_out == 0 else abs(b_mr) * sqrt((o["se"] / b_out) ** 2 + (se_exp / b_exp) ** 2)
    pv = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
    results.append({"gene": gene, "b_exp": b_exp, "b_out": o["beta"],
                    "beta_mr": b_mr, "se_mr": se_mr, "pval": pv,
                    "OR": 2.718281828459045 ** b_mr})

# FDR
n = len(results); order = sorted(range(n), key=lambda i: results[i]["pval"]); adj = [1.0]*n
for rk, i in enumerate(order, 1):
    adj[i] = min(results[i]["pval"]*n/rk, 1.0)
for i in range(n-2, -1, -1):
    adj[order[i]] = min(adj[order[i]], adj[order[i+1]])
for i in range(n):
    results[i]["fdr"] = adj[i]

with open("03_Analysis/data/meta_mr_results.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(results[0].keys()))
    w.writeheader(); w.writerows(results)

serg = [r for r in results if r["gene"] == "SERPING1"]
for r in serg:
    print(f"SERPING1 (META): OR={r['OR']:.3f} 95%CI={2.718281828459045**(r['beta_mr']-1.96*r['se_mr']):.3f}-{2.718281828459045**(r['beta_mr']+1.96*r['se_mr']):.3f} p={r['pval']:.2e} FDR={r['fdr']:.3f}")
print(f"总基因: {len(results)}, FDR<0.05: {sum(1 for r in results if r['fdr']<0.05)}")
