#!/usr/bin/env python3
"""强化 L4：TGR5(GPBAR1) 的 (1) Steiger 方向性 (2) 多 SNP IVW（独立 cis-eQTL 信号）。
eQTLGen 里 GPBAR1 有多个独立 cis-eQTL 信号（不同 MAF 群体），选取代表 SNP 做 IVW 补单 SNP Wald 短板。
结局：BBJ CC + BBJ META CC。
"""
import gzip, zipfile, csv
from math import sqrt
from scipy import stats

OUT = "F:/Researching/CRC_Microbiota/03_Analysis/host_axis"
EQTL = "02_Data/eQTL/eqtlgen_cis_signif.txt.gz"
BASE = "02_Data/GWAS"

# 1) 读 GPBAR1 全部 cis-eQTL
eqtls = []
with gzip.open(EQTL, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["GeneSymbol"]] != "GPBAR1":
            continue
        ch, pos = int(p[ix["SNPChr"]]), int(float(p[ix["SNPPos"]]))
        if ch == 6 and 25500000 <= pos <= 34000000:
            continue
        eqtls.append({"snp": p[ix["SNP"]], "pos": pos,
                      "aA": p[ix["AssessedAllele"]], "oA": p[ix["OtherAllele"]],
                      "Z": float(p[ix["Zscore"]]), "N": float(p[ix["NrSamples"]])})
print(f"GPBAR1 cis-eQTL 总数: {len(eqtls)}")

# 2) 按 MAF 群体选独立信号代表（用 Z 近似 MAF：|Z| 大 + 位置分组）
#    主信号：pos 219.0-219.15Mb, 次信号：pos 219.20-219.24Mb, 反方向：218.9-219.0Mb
def top_by_pos(eqtls, lo, hi):
    sub = [e for e in eqtls if lo <= e["pos"] <= hi]
    return max(sub, key=lambda e: abs(e["Z"])) if sub else None

sig_main = top_by_pos(eqtls, 219050000, 219150000)   # 主信号
sig_sec  = top_by_pos(eqtls, 219190000, 219240000)   # 次信号
sig_neg  = top_by_pos(eqtls, 218970000, 219000000)   # 反方向(可能的独立信号)
reps = [s for s in (sig_main, sig_sec, sig_neg) if s]
for s in reps:
    print(f"  代表 SNP: {s['snp']} pos={s['pos']} Z={s['Z']:.2f} N={s['N']}")

# 3) 提取结局
def extract(zipf, inner, target):
    out = {}
    with zipfile.ZipFile(zipf) as z, gzip.open(z.open(inner), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(hdr)}
        eaf_cols = ["AF_Allele2"] if "AF_Allele2" in ix else ["AF_Allele2_BBJ", "AF_Allele2_UKB", "AF_Allele2_FG"]
        for line in fh:
            p = line.rstrip("\n").split("\t")
            try:
                ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
            except (ValueError, IndexError):
                continue
            if (ch, pos) in target:
                eaf = None
                for ec in eaf_cols:
                    try:
                        eaf = float(p[ix[ec]]); break
                    except (ValueError, IndexError):
                        continue
                if eaf is None:
                    continue
                out[(ch, pos)] = {"EA": p[ix["Allele2"]], "OA": p[ix["Allele1"]],
                                  "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
                                  "eaf": eaf}
    return out

target = {(2, s["pos"]): s for s in reps}
out_cc   = extract(f"{BASE}/hum0197.v3.BBJ.CC.v1.zip",
                   "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz", target)
out_meta = extract(f"{BASE}/hum0197.v3.META.CC.v1.zip",
                   "hum0197.v3.META.CC.v1/GWASsummary_CRC_META_SakaueKanai2020.auto.txt.gz", target)

# 4) Wald + IVW + Steiger
def wald(e, o):
    if o["EA"] == e["aA"]:
        b_out = o["beta"]
    elif o["EA"] == e["oA"]:
        b_out = -o["beta"]
    else:
        return None
    maf = min(o["eaf"], 1 - o["eaf"])
    if maf <= 0:
        return None
    b_exp = e["Z"] / sqrt(2 * maf * (1 - maf) * e["N"])
    b_mr = b_out / b_exp
    se_mr = abs(o["se"] / b_exp)
    p = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
    # Steiger r2
    r2_exp = e["Z"]**2 / (e["Z"]**2 + e["N"] - 2)
    r2_out = 2 * b_out**2 * maf * (1 - maf)
    return {"snp": e["snp"], "Z_exp": e["Z"], "b_exp": b_exp, "b_out": b_out,
            "b_mr": b_mr, "se_mr": se_mr, "p": p, "OR": __import__("math").exp(b_mr),
            "r2_exp": r2_exp, "r2_out": r2_out, "steiger_ok": r2_exp > r2_out}

rows = []
for oname, out in (("BBJ_CC", out_cc), ("BBJ_META", out_meta)):
    wr = [wald(e, out[(2, e["pos"])]) for e in reps if (2, e["pos"]) in out]
    wr = [w for w in wr if w]
    # Wald per SNP
    for w in wr:
        rows.append({"outcome": oname, "method": "Wald", **w})
    # IVW (multi-SNP)
    if len(wr) >= 2:
        b_ivw = sum(w["b_mr"] / w["se_mr"]**2 for w in wr) / sum(1 / w["se_mr"]**2 for w in wr)
        se_ivw = 1 / sqrt(sum(1 / w["se_mr"]**2 for w in wr))
        p_ivw = 2 * (1 - stats.norm.cdf(abs(b_ivw / se_ivw)))
        rows.append({"outcome": oname, "method": "IVW", "snp": "+".join(w["snp"] for w in wr),
                     "Z_exp": sum(w["Z_exp"] for w in wr)/len(wr), "b_exp": None, "b_out": None,
                     "b_mr": b_ivw, "se_mr": se_ivw, "p": p_ivw,
                     "OR": __import__("math").exp(b_ivw),
                     "r2_exp": max(w["r2_exp"] for w in wr), "r2_out": max(w["r2_out"] for w in wr),
                     "steiger_ok": all(w["steiger_ok"] for w in wr)})

# 输出
cols = ["outcome", "method", "snp", "Z_exp", "b_mr", "se_mr", "p", "OR", "r2_exp", "r2_out", "steiger_ok"]
with open(f"{OUT}/tgr5_l4_strengthen.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow(r)

print("\n=== TGR5 L4 强化结果 ===")
for r in rows:
    print(f"  {r['outcome']:9s} {r['method']:5s} SNP={r['snp']:30s} OR={r['OR']:.3f} p={r['p']:.3g} "
          f"r2_exp={r['r2_exp']:.4g} r2_out={r['r2_out']:.4g} steiger_ok={r['steiger_ok']}")
print("写出:", f"{OUT}/tgr5_l4_strengthen.tsv")
