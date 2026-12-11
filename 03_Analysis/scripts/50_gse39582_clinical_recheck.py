#!/usr/bin/env python3
"""GSE39582 生存/侧别复核 + 落盘（零依赖）。

为什么存在：17_gse39582_extract.py 只留了 mmr.status，所以正文里
「OS HR 1.066 per SD, P=0.387」和「右侧 7.64 vs 左侧 7.47, P=0.036」两个数
在 03_Analysis 里没有任何可对的文件（11-17 那轮是从 series matrix 现算的，没存中间表）。
本脚本从 series matrix 重新抽 os.delay/os.event/tumor.location 落盘，并用
47_eastasian_recheck 同一套 stdlib Cox（Breslow）+ Mann-Whitney 复算。
用法：python 50_gse39582_clinical_recheck.py
⚠️ Round 2（88_）：本脚本的 OS/侧别是 all-tissue 口径（含 19 例非瘤黏膜）；
稿件现用纯肿瘤值（OS HR 1.031 P=0.682 n=562/191；侧别 7.70/7.51 P=0.020），
由 88_reviewers_round2_reanalyses.py 重算。本脚本保留为 all-tissue 历史溯源。
"""
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
SM = HERE.parents[1] / "02_Data" / "GEO" / "GSE39582_series_matrix.txt.gz"
OUT = HERE.parents[1] / "03_Analysis" / "data" / "gse39582_serping1_clinical.tsv"
PROBE = "200986_at"


def z2p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def cox(rows):
    """rows=[(time,event,x_z)] -> (beta, se, p, n, events)，Breslow 并列。"""
    ev = sum(r[1] for r in rows)
    if ev < 3:
        return None
    order = sorted(rows, key=lambda r: r[0])
    times = defaultdict(list)
    for t, e, x in order:
        times[t].append((e, x))
    keys = sorted(times)
    beta = 0.0
    for _ in range(200):
        risk = {}
        s0 = s1 = s2 = 0.0
        for t in reversed(keys):
            for e, x in times[t]:
                ex = math.exp(beta * x)
                s0 += ex
                s1 += x * ex
                s2 += x * x * ex
            risk[t] = (s0, s1, s2)
        g1 = H = 0.0
        for t in keys:
            S0, S1, S2 = risk[t]
            xs = [x for e, x in times[t] if e == 1]
            d = len(xs)
            if d == 0:
                continue
            mu = S1 / S0
            g1 += sum(xs) - d * mu
            H += d * (S2 / S0 - mu * mu)
        if H <= 0:
            return None
        step = g1 / H
        beta += step
        if abs(step) < 1e-9:
            se = 1.0 / math.sqrt(H)
            return beta, se, z2p(beta / se), len(rows), ev
    return None


def mwu(a, b):
    N = len(a) + len(b)
    allv = a + b
    ranks = sorted(range(N), key=lambda i: allv[i])
    rank_of = [0.0] * N
    i = 0
    tie = 0
    while i < N:
        j = i
        while j + 1 < N and allv[ranks[j + 1]] == allv[ranks[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            rank_of[ranks[k]] = avg
        t = j - i + 1
        tie += t ** 3 - t
        i = j + 1
    n1, n2 = len(a), len(b)
    U = sum(rank_of[i] for i in range(n1)) - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2.0
    sd = math.sqrt(n1 * n2 / 12.0 * ((N + 1) - tie / (N * (N - 1))))
    z = (U - mu) / sd
    return z, z2p(z)


# ---- 解析 series matrix ----
ids, chars, exp = [], [], {}
with gzip.open(SM, "rt", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith("!Sample_title"):
            pass
        elif line.startswith("!Sample_geo_accession"):
            ids = [c.strip('"') for c in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append(line)
        elif line.startswith("!series_matrix_table_begin"):
            break
    for line in fh:
        if line.startswith("!") or line.startswith("ID_REF"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) > 1 and p[0].strip('"') == PROBE:
            exp = {k: v.strip('"') for k, v in zip(ids, [x.strip('"') for x in p[1:]])}
            break

fields = [dict() for _ in ids]
for line in chars:
    vals = [c.strip('"') for c in line.split("\t")[1:]]
    for i, v in enumerate(vals):
        if i >= len(fields):
            break
        if ": " in v:
            k, val = v.split(": ", 1)
            fields[i][k.lower()] = val
print("样本数:", len(ids), "| 探针命中:", len(exp))
print("characteristics 键:", sorted({k for f in fields for k in f})[:14])

rows = []
for s in ids:
    f = fields[ids.index(s)]
    if s not in exp:
        continue
    rows.append({"sample": s, "SERPING1": float(exp[s]),
                 "os_months": f.get("os.delay (months)", ""), "os_event": f.get("os.event", ""),
                 "location": f.get("tumor.location", ""), "mmr": f.get("mmr.status", "")})
with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["sample", "SERPING1", "os_months", "os_event", "location", "mmr"], delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print("->", OUT, len(rows), "行")
print("os.event 取值:", Counter(r["os_event"] for r in rows).most_common())
print("tumor.location 取值:", Counter(r["location"] for r in rows).most_common())

# ---- 复算 OS（连续 Cox per SD）----
surv = []
for r in rows:
    try:
        t = float(r["os_months"])
        ov = r["os_event"].strip()
        e = int(float(ov)) if ov not in ("", "N/A") else (1 if ov.lower().startswith("dead") else 0)  # 该矩阵 1=死亡
    except ValueError:
        continue
    if t >= 0:      # 正文 n=579/194 events 含 os.delay=0 的死亡；用 t>0 会掉到 573/190
        surv.append((t, e, r["SERPING1"]))
m = sum(x[2] for x in surv) / len(surv)
sd = math.sqrt(sum((x[2] - m) ** 2 for x in surv) / (len(surv) - 1))
res = cox([(t, e, (x - m) / sd) for t, e, x in surv])
if res:
    b, se, p, n, ev = res
    print(f"GSE39582 OS per SD: HR={math.exp(b):.3f} ({math.exp(b-1.96*se):.3f}-{math.exp(b+1.96*se):.3f}) P={p:.3g} (n={n}, events={ev})  <- 正文 HR 1.066, P=0.387")
else:
    print("OS 拟合失败")

# ---- 复算侧别（proximal=right vs distal=left）----
groups = defaultdict(list)
for r in rows:
    loc = r["location"].lower()
    if "proximal" in loc:
        groups["right"].append(r["SERPING1"])
    elif "distal" in loc:
        groups["left"].append(r["SERPING1"])
def median(v):
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0   # 偶数取两中均值

if len(groups) == 2:
    a, b_ = groups["right"], groups["left"]
    z, p = mwu(a, b_)
    print(f"GSE39582 侧别: right(proximal) median={median(a):.2f} (n={len(a)}) vs "
          f"left(distal) median={median(b_):.2f} (n={len(b_)}) P={p:.3g}  <- 正文 7.64 vs 7.47, P=0.036")
    print("   均值:", round(sum(a)/len(a), 2), round(sum(b_)/len(b_), 2))
else:
    print("侧别分组不足，tumor.location 取值见上")
