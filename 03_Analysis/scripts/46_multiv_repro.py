#!/usr/bin/env python3
"""多工具 MR 复核（零依赖版，base python 无 numpy 也能跑）。

为什么存在：38_fig2_forest_combined.py 的 panel b/c 数值是手打进图的，
03_Analysis 里没有对应的落盘结果，投稿前必须能从原始数据复算。
本脚本做两件事并全部落盘：
  1) 从 CKB SERPING1 cis-pQTL + BBJ CRC zip 复算 3-IV 的 Wald/IVW/加权中位数/leave-one-out
  2) 用 Ensembl REST pairwise LD 查 1000G EAS 两两 r²（Methods 如实报告 r²=0.20，
     距离聚类只是独立性代理，2026-11-22 审计后口径）
输出：03_Analysis/data/serping1_multiv_repro.tsv + logs/serping1_multiv_repro.log
"""
import csv
import gzip
import json
import math
import urllib.parse
import urllib.request
import zipfile

from pyliftover import LiftOver

PQ = "02_Data/pQTL/SERPING1_pqtl.tsv.gz"
BBJ_ZIP = "02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
CHAIN = "02_Data/GWAS/hg38ToHg19.over.chain.gz"
OUT_TSV = "03_Analysis/data/serping1_multiv_repro.tsv"
CIS = (11, 56_000_000, 59_000_000)
CLUMP_KB = 500
POP = "1000GENOMES:phase_3:EAS"


def z2p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


# 1) cis 显著变异 + 距离聚类（>500 kb）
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
        pv = float(p[ix["p_value"]])
        if pv >= 5e-6:
            continue
        rows.append({"pos": pos, "pv": pv, "beta": float(p[ix["beta"]]),
                     "se": float(p[ix["standard_error"]]), "ea": p[ix["effect_allele"]],
                     "oa": p[ix["other_allele"]], "rsid": p[ix.get("rsid", -1)] if "rsid" in ix else ""})
rows.sort(key=lambda r: r["pv"])
sig = []
for r in rows:
    if not any(abs(r["pos"] - s["pos"]) < CLUMP_KB * 1000 for s in sig):
        sig.append(r)
print(f"p<5e-6 且相距 >500 kb 的 cis 信号: {len(sig)} 个")

lo = LiftOver(CHAIN)
for r in sig:
    res = lo.convert_coordinate("chr11", r["pos"])
    r["hg19"] = res[0][1] if res else None

# 2) BBJ CRC 结局
target = {(11, r["hg19"]) for r in sig if r["hg19"]}
found = {}
with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_INNER), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    bix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            key = (int(float(p[bix["CHR"]])), int(float(p[bix["POS"]])))
        except (ValueError, IndexError):
            continue
        if key in target:
            found[key] = p
print(f"BBJ 匹配: {len(found)}/{len(sig)}")

# 3) 对齐 + Wald ratio
ivs = []
for r in sig:
    if not r["hg19"]:
        print(f"  [liftover 失败] chr11:{r['pos']:,}")
        continue
    o = found.get((11, r["hg19"]))
    if o is None:
        print(f"  [不在 BBJ] chr11:{r['pos']:,}")
        continue
    b_out, se_out = float(o[bix["BETA"]]), float(o[bix["SE"]])
    A2 = o[bix["Allele2"]]                     # BBJ BETA 对应 Allele2
    if A2 == r["oa"]:
        b_out = -b_out
    elif A2 != r["ea"]:
        print(f"  [等位不符] chr11:{r['pos']:,} pQTL {r['ea']}/{r['oa']} vs BBJ {o[bix['Allele1']]}/{A2}")
        continue
    wr = b_out / r["beta"]
    se_wr = se_out / abs(r["beta"])   # IVW 权重用一阶近似（固定效应 IVW 惯例，与 23_/54_ 一致）
    # 单工具报告口径：full delta-method SE（含暴露不确定项），与 04_/77_ 一致
    se_full = se_wr if b_out == 0 else abs(wr) * math.sqrt((se_out / b_out) ** 2 + (r["se"] / r["beta"]) ** 2)
    ivs.append({"pos": r["pos"], "hg19": r["hg19"], "ea": r["ea"], "oa": r["oa"],
                "beta": r["beta"], "se": r["se"], "pv": r["pv"], "rsid": r["rsid"],
                "b_out": b_out, "se_out": se_out, "wr": wr, "se_wr": se_wr, "se_full": se_full,
                "w": 1.0 / se_wr ** 2, "F": (r["beta"] / r["se"]) ** 2})
    print(f"  chr11:{r['pos']:,} {r['ea']}/{r['oa']} b_exp={r['beta']:.4f} F={(r['beta']/r['se'])**2:.0f} "
          f"Wald_OR={math.exp(wr):.3f} ({math.exp(wr - 1.96 * se_full):.3f}-{math.exp(wr + 1.96 * se_full):.3f}) p={z2p(wr / se_full):.2e}")

n = len(ivs)
if n < 2:
    raise SystemExit(f"只有 {n} 个有效 IV，无法多工具")


def pooled(sub):
    W = sum(i["w"] for i in sub)
    b = sum(i["w"] * i["wr"] for i in sub) / W
    se = math.sqrt(1.0 / W)
    return b, se, math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se), z2p(b / se)


b, se, o, lo_, hi, p = pooled(ivs)
print(f"\nIVW ({n} IV): OR={o:.3f} ({lo_:.3f}-{hi:.3f}) p={p:.2e}")
tot = sum(i["w"] for i in ivs)
cum = 0.0
for i in sorted(ivs, key=lambda x: x["wr"]):
    cum += i["w"]
    if cum >= tot / 2:
        print(f"Weighted median: OR={math.exp(i['wr']):.3f}")
        break
for j in range(n):
    bb, ss, oo, l_, h_, pp = pooled([i for k, i in enumerate(ivs) if k != j])
    print(f"leave-one-out drop IV{j + 1} (chr11:{ivs[j]['pos']:,}): OR={oo:.3f} ({l_:.3f}-{h_:.3f}) p={pp:.2e}")

with open(OUT_TSV, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["hg38_pos", "hg19_pos", "ea", "oa", "beta_exp", "se_exp", "F", "p_exp",
                "beta_out", "se_out", "wald_or", "wald_lo", "wald_hi", "wald_p"])
    for i in ivs:
        w.writerow([i["pos"], i["hg19"], i["ea"], i["oa"], round(i["beta"], 6), round(i["se"], 6),
                    round(i["F"], 1), f"{i['pv']:.3e}", round(i["b_out"], 6), round(i["se_out"], 6),
                    round(math.exp(i["wr"]), 4), round(math.exp(i["wr"] - 1.96 * i["se_full"]), 4),
                    round(math.exp(i["wr"] + 1.96 * i["se_full"]), 4), f"{z2p(i['wr'] / i['se_full']):.3e}"])
print(f"\n-> {OUT_TSV}")

# 4) 1000G EAS 两两 r²（Ensembl pairwise，window 无关）
print("\n=== 两两 LD (1000G EAS, Ensembl pairwise) ===")
pos2rs = {}
for i in ivs:
    try:
        d = json.load(urllib.request.urlopen(
            urllib.request.Request(f"https://rest.ensembl.org/overlap/region/human/11:{i['pos']}-{i['pos']}?feature=variation",
                                   headers={"Content-Type": "application/json"}), timeout=30))
        pos2rs[i["pos"]] = d[0]["id"] if d else None
    except Exception as e:
        pos2rs[i["pos"]] = None
        print(f"  {i['pos']:,} rsID ERROR {e}")
print("  rsIDs:", pos2rs)
for a in range(n):
    for bb_ in range(a + 1, n):
        p1, p2 = ivs[a]["pos"], ivs[bb_]["pos"]
        r1, r2v = pos2rs.get(p1), pos2rs.get(p2)
        if not r1 or not r2v:
            print(f"  {p1:,} vs {p2:,}: rsID 缺失，无法查 LD")
            continue
        url = f"https://rest.ensembl.org/ld/human/pairwise/{r1}/{r2v}?population_name={urllib.parse.quote(POP)}"
        try:
            d = json.load(urllib.request.urlopen(urllib.request.Request(url, headers={"Content-Type": "application/json"}), timeout=30))
            print(f"  {r1} vs {r2v}: r2={d[0].get('r2')} D'={d[0].get('d_prime')}")
        except Exception as e:
            print(f"  {r1} vs {r2v}: LD ERROR {e}")
