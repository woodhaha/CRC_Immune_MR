#!/usr/bin/env python3
"""修正版 ProteoNexus 欧洲 cis-pQTL IVW -> BBJ CRC。

原 14_proteonexus_ivw.py 的 bug：IVW 权重 w = 1/se_exp^2（暴露 SE），
且 se_ivw = sqrt(1/sum(w)) —— 这忽略了结局(CRC)的不确定性，导致 CI 假紧。

正确 Wald ratio IVW：
  wr_i = b_out_i / b_exp_i
  se_wr_i = se_out_i / |b_exp_i|   (一阶 delta 法)
  w_i = 1/se_wr_i^2 = b_exp_i^2 / se_out_i^2
  b_ivw = sum(w_i wr_i)/sum(w_i),  se_ivw = sqrt(1/sum(w_i))
"""
import gzip, zipfile, math
from scipy import stats

pq = "02_Data/pQTL/SERPING1_proteonexus_pqtl.gz"

# 1) SERPING1 cis 区域显著 cis-pQTL（同原脚本）
cis = []
with gzip.open(pq, "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["chr"]] == "11" and 57000000 <= int(p[ix["ps"]]) <= 59500000:
            if float(p[ix["p_wald"]]) < 5e-8:
                cis.append(p)

cis.sort(key=lambda p: float(p[ix["p_wald"]]))
signals = []
for p in cis:
    pos = int(p[ix["ps"]])
    if not any(abs(pos - int(s[ix["ps"]])) < 500000 for s in signals):
        signals.append(p)
print(f"独立 cis 信号数: {len(signals)}")

# 2) BBJ CRC 结局
target = {(11, int(s[ix["ps"]])): s for s in signals}
bbj = {}
with zipfile.ZipFile("02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip") as z, \
     gzip.open(z.open("hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"), "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    bix = {c: i for i, c in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(float(p[bix["CHR"]])); pp = int(float(p[bix["POS"]]))
        except (ValueError, IndexError):
            continue
        if (c, pp) in target:
            bbj[(c, pp)] = p

# 3) 正确 IVW
ratios = []
for s in signals:
    key = (11, int(s[ix["ps"]]))
    o = bbj.get(key)
    if o is None:
        continue
    EA, OA = o[bix["Allele2"]], o[bix["Allele1"]]
    b_out = float(o[bix["BETA"]]); se_out = float(o[bix["SE"]])
    if OA == s[ix["allele1"]]:
        b_out = -b_out
    elif EA == s[ix["allele1"]]:
        pass
    else:
        continue
    b_exp = float(s[ix["beta"]]); se_exp = float(s[ix["se"]])
    wr = b_out / b_exp
    se_wr = se_out / abs(b_exp)   # IVW 权重用一阶近似（固定效应 IVW 惯例）
    # 单工具报告口径：full delta-method SE（含暴露不确定项），与 04_/77_ 一致
    se_wr_full = se_wr if b_out == 0 else abs(wr) * math.sqrt((se_out / b_out) ** 2 + (se_exp / b_exp) ** 2)
    p_full = 2 * (1 - stats.norm.cdf(abs(wr / se_wr_full)))
    w = 1.0 / se_wr**2
    ratios.append((s[ix["rs"]], b_exp, se_exp, b_out, se_out, wr, se_wr, w))
    print(f"  rs{s[ix['rs']]}  b_exp={b_exp:.4f} se_exp={se_exp:.4f} | "
          f"b_out={b_out:.4f} se_out={se_out:.4f} | Wald={wr:.4f} se_wald={se_wr:.4f} "
          f"se_full={se_wr_full:.4f} OR={math.exp(wr):.3f} "
          f"CI_full={math.exp(wr-1.96*se_wr_full):.3f}-{math.exp(wr+1.96*se_wr_full):.3f} p_full={p_full:.2e}")

num = sum(r[7]*r[5] for r in ratios)
den = sum(r[7] for r in ratios)
b_ivw = num/den
se_ivw = math.sqrt(1.0/den)
p_ivw = 2*(1-stats.norm.cdf(abs(b_ivw/se_ivw)))
print(f"\n=== 修正后 IVW ({len(ratios)}/{len(signals)} 信号) ===")
print(f"IVW beta = {b_ivw:.4f}  se = {se_ivw:.4f}  z = {b_ivw/se_ivw:.2f}")
print(f"OR = {math.exp(b_ivw):.3f}  95%CI {math.exp(b_ivw-1.96*se_ivw):.3f}-{math.exp(b_ivw+1.96*se_ivw):.3f}  p = {p_ivw:.2e}")

# 对比：原 bug 版
w_old = sum(1.0/r[2]**2 for r in ratios)
b_old = sum((1.0/r[2]**2)*r[5] for r in ratios)/w_old
se_old = math.sqrt(1.0/w_old)
print(f"\n[原bug版对比] OR = {math.exp(b_old):.3f}  95%CI {math.exp(b_old-1.96*se_old):.3f}-{math.exp(b_old+1.96*se_old):.3f}  (se={se_old:.4f})")
