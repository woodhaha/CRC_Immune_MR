#!/usr/bin/env python3
"""SERPING1 多工具 MR（CKB 东亚 cis-pQTL -> BBJ CRC）。

独立工具：距离聚类 >500kb（近似 LD，替代 plink+1000G EAS）。
方法：IVW + 加权中位数 + MR-Egger + leave-one-out。
结局直接从 BBJ GWAS zip 读（不用单工具预处理的 outcome_CC.tsv）。
"""
import gzip, os, csv, zipfile
from math import sqrt, exp
import numpy as np
from scipy import stats
from pyliftover import LiftOver

PQ = "02_Data/pQTL/SERPING1_pqtl.tsv.gz"
BBJ_ZIP = "02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
CHAIN = "02_Data/GWAS/hg38ToHg19.over.chain.gz"
CIS = (11, 56_000_000, 59_000_000)
CLUMP_KB = 500

# 1) cis 信号 + 距离聚类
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
        if float(p[ix["p_value"]]) >= 5e-6:
            continue
        rows.append({"pos": pos, "pv": float(p[ix["p_value"]]),
                     "beta": float(p[ix["beta"]]), "se": float(p[ix["standard_error"]]),
                     "ea": p[ix["effect_allele"]], "oa": p[ix["other_allele"]]})
rows.sort(key=lambda r: r["pv"])
sig = []
for r in rows:
    if not any(abs(r["pos"] - s["pos"]) < CLUMP_KB*1000 for s in sig):
        sig.append(r)
print(f"独立 cis 信号 (>500kb): {len(sig)} 个")

# 2) liftover hg38->hg19
lo = LiftOver(CHAIN)
for r in sig:
    res = lo.convert_coordinate("chr11", r["pos"])
    r["hg19"] = res[0][1] if res else None

# 3) BBJ CRC 结局（直接读 zip）
target = set((11, r["hg19"]) for r in sig if r["hg19"])
out = {}
with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_INNER), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    bix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            ch = int(float(p[bix["CHR"]])); pos = int(float(p[bix["POS"]]))
        except (ValueError, IndexError):
            continue
        if (ch, pos) in target:
            out[(ch, pos)] = p
print(f"BBJ 匹配到: {len(out)}/{len(sig)} 个信号")

# 4) 对齐 + Wald ratio（BBJ effect = Allele2）
ivs = []
for r in sig:
    if r["hg19"] is None:
        continue
    o = out.get((11, r["hg19"]))
    if o is None:
        print(f"  [缺失] chr11:{r['pos']:,} (hg19:{r['hg19']:,}) 不在 BBJ")
        continue
    b_out = float(o[bix["BETA"]]); se_out = float(o[bix["SE"]])
    A1, A2 = o[bix["Allele1"]], o[bix["Allele2"]]   # BBJ BETA 对应 Allele2
    if A2 == r["ea"]:
        pass
    elif A2 == r["oa"]:
        b_out = -b_out
    else:
        print(f"  [等位不符] chr11:{r['pos']:,}  pQTL {r['ea']}/{r['oa']} vs BBJ {A1}/{A2}")
        continue
    b_exp, se_exp = r["beta"], r["se"]
    wr = b_out / b_exp
    se_wr = se_out / abs(b_exp)
    ivs.append({"pos": r["pos"], "hg19": r["hg19"], "ea": r["ea"], "oa": r["oa"],
                "b_exp": b_exp, "se_exp": se_exp, "b_out": b_out, "se_out": se_out,
                "wr": wr, "se_wr": se_wr, "w": 1.0/se_wr**2, "pv": r["pv"]})
    print(f"  chr11:{r['pos']:,} {r['ea']}/{r['oa']} b_exp={b_exp:.4f} b_out={b_out:.4f} "
          f"Wald={wr:.4f} se={se_wr:.4f} F={(b_exp/se_exp)**2:.0f}")

n = len(ivs)
if n < 2:
    print(f"\n只有 {n} 个有效 IV，无法做多工具。退出。")
    raise SystemExit(0)
print(f"\n有效 IV: {n} 个")

def or_p(b, se):
    return exp(b), exp(b-1.96*se), exp(b+1.96*se), 2*(1-stats.norm.cdf(abs(b/se)))

# 5) IVW
b_ivw = sum(i["w"]*i["wr"] for i in ivs) / sum(i["w"] for i in ivs)
se_ivw = sqrt(1.0/sum(i["w"] for i in ivs))
o, lo_, hi, p = or_p(b_ivw, se_ivw)
print(f"\n=== IVW ===")
print(f"  OR={o:.3f}  95%CI {lo_:.3f}-{hi:.3f}  p={p:.2e}")

# 6) 加权中位数
order = sorted(ivs, key=lambda i: i["wr"])
cum = 0; total = sum(i["w"] for i in ivs); wmed = None
for i in order:
    cum += i["w"]
    if cum >= total/2:
        wmed = i["wr"]; break
print(f"\n=== 加权中位数 ===")
print(f"  beta={wmed:.4f}  OR={exp(wmed):.3f}")

# 7) MR-Egger
X = np.array([[i["b_exp"], 1.0] for i in ivs])
Y = np.array([i["b_out"] for i in ivs])
beta_egger, *_ = np.linalg.lstsq(X, Y, rcond=None)
slope, intercept = beta_egger[0], beta_egger[1]
resid = Y - X @ beta_egger
dof = n - 2
sigma2 = (resid @ resid) / dof if dof > 0 else 0
cov = sigma2 * np.linalg.inv(X.T @ X) if dof > 0 else np.zeros((2,2))
se_slope = sqrt(cov[0,0]); se_int = sqrt(cov[1,1])
p_int = 2*(1-stats.norm.cdf(abs(intercept/se_int))) if se_int > 0 else 1.0
print(f"\n=== MR-Egger ===")
print(f"  slope={slope:.4f} se={se_slope:.4f}  OR={exp(slope):.3f}")
print(f"  intercept={intercept:.4f} se={se_int:.4f}  p_intercept={p_int:.3e}  (截距p>0.05则无显著多效性)")

# 8) leave-one-out
print(f"\n=== leave-one-out (IVW) ===")
for j in range(n):
    rest = [i for k, i in enumerate(ivs) if k != j]
    b = sum(i["w"]*i["wr"] for i in rest) / sum(i["w"] for i in rest)
    se = sqrt(1.0/sum(i["w"] for i in rest))
    o, lo_, hi, _ = or_p(b, se)
    print(f"  去掉 chr11:{ivs[j]['pos']:,}  ->  OR={o:.3f} ({lo_:.3f}-{hi:.3f})")

# 9) 单工具 lead 对比
lead = min(ivs, key=lambda i: i["pv"])
print(f"\n=== 单工具(lead)对比 ===")
print(f"  Wald OR={exp(lead['wr']):.3f}  95%CI {exp(lead['wr']-1.96*lead['se_wr']):.3f}-{exp(lead['wr']+1.96*lead['se_wr']):.3f}")
