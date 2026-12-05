#!/usr/bin/env python3
"""SERPING1 欧洲(ProteoNexus N=33,325) cis-pQTL 多 IV IVW -> BBJ CRC
堵 #1 弱工具：用欧洲大样本 pQTL 的多个独立 cis 信号做 IVW

⚠️ BUG（已修，勿复用本脚本输出）：
本脚本 IVW 权重 w = 1/se_exp^2（暴露 SE），se_ivw = sqrt(1/sum(w)) ——
忽略了结局(CRC) SE，导致 CI 假紧（0.664-0.682）。
正确 Wald-ratio IVW：se_wr = se_out/|b_exp|，w = 1/se_wr^2 = b_exp^2/se_out^2。
修正版见 23_proteonexus_ivw_fixed.py，正确结果 OR 0.687 (0.551-0.857, P=8.7e-4)。
"""
import gzip, zipfile, csv, math
from scipy import stats

# 1) SERPING1 cis 区域 (chr11:57.0-59.5Mb, hg19) 显著 cis-pQTL
pq = "02_Data/pQTL/SERPING1_proteonexus_pqtl.gz"
cis = []
with gzip.open(pq, "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(h)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["chr"]] == "11" and 57000000 <= int(p[ix["ps"]]) <= 59500000:
            if float(p[ix["p_wald"]]) < 5e-8:
                cis.append(p)

# 2) 粗略去 LD（按位置，>500kb 视为独立信号），取每信号最强 SNP
cis.sort(key=lambda p: float(p[ix["p_wald"]]))
signals = []
for p in cis:
    pos = int(p[ix["ps"]])
    if not any(abs(pos - int(s[ix["ps"]])) < 500000 for s in signals):
        signals.append(p)
print(f"独立 cis 信号数（>500kb 间隔）: {len(signals)}")
for s in signals[:10]:
    print(f"  rs{s[ix['rs']]} chr11:{s[ix['ps']]} EA={s[ix['allele1']]} beta={s[ix['beta']]} se={s[ix['se']]} p={s[ix['p_wald']]}")

# 3) BBJ CRC 结局抽取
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

# 4) 每个信号的 Wald ratio + IVW
ratios = []
for s in signals:
    key = (11, int(s[ix["ps"]]))
    o = bbj.get(key)
    if o is None:
        continue
    EA, OA = o[bix["Allele2"]], o[bix["Allele1"]]  # BBJ effect = Allele2
    b_out = float(o[bix["BETA"]]); se_out = float(o[bix["SE"]])
    # 对齐：pQTL EA(allele1) vs BBJ effect(Allele2)
    if OA == s[ix["allele1"]]:  # BBJ Allele1 = pQTL EA -> BBJ effect 是 Allele2，需翻转
        b_out = -b_out
    elif EA == s[ix["allele1"]]:
        pass
    else:
        continue
    b_exp = float(s[ix["beta"]]); se_exp = float(s[ix["se"]])
    w = 1.0 / se_exp**2
    wr = b_out / b_exp
    ratios.append((s[ix["rs"]], b_exp, b_out, wr, w))
    print(f"  rs{s[ix['rs']]} b_exp={b_exp:.4f} b_out={b_out:.4f} Wald={wr:.4f}")

# IVW（加权平均 Wald ratio）
num = sum(r[4] * r[3] for r in ratios)
den = sum(r[4] for r in ratios)
print(f"IVW 用到的 IV: {len(ratios)}/{len(signals)}")

b_ivw = num / den if den else float("nan")
se_ivw = math.sqrt(1.0 / den) if den else float("nan")
p_ivw = 2 * (1 - stats.norm.cdf(abs(b_ivw / se_ivw))) if se_ivw else 1.0
print(f"\n=== SERPING1 欧洲 cis-pQTL IVW -> BBJ CRC ===")
print(f"IVW beta = {b_ivw:.4f}  se = {se_ivw:.4f}")
print(f"OR = {math.exp(b_ivw):.3f}  95%CI {math.exp(b_ivw-1.96*se_ivw):.3f}-{math.exp(b_ivw+1.96*se_ivw):.3f}  p = {p_ivw:.2e}")
