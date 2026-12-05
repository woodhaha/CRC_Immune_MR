#!/usr/bin/env python3
"""东亚三队列 SERPING1 预后复核（纯标准库，无需 lifelines/numpy）。

为什么存在：45_eastasian_validation.py 依赖 lifelines（本机没装），且 GSE192667 要读
项目外的 GSE192667_RAW.tar；正文里 HR 1.458/1.190/0.928 与 MSI P=0.90 没有任何落盘来源。
这里直接从它已导出的 03_Analysis/data/gse*_serping1.tsv 复算：单协变量 Cox PH
（Breslow 处理并列，Newton-Raphson，z=beta/se，p=erfc(|z|/sqrt2)）+ Mann-Whitney（并列校正正态近似）。
用法：python 47_eastasian_recheck.py     输出同时落盘 logs/eastasian_recheck.txt
"""
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


def z2p(z):
    return math.erfc(abs(z) / math.sqrt(2.0))


def cox(rows):
    """rows = [(time, event, x_z)]。返回 (beta, se, p, n, events)。"""
    n = len(rows)
    ev = sum(r[1] for r in rows)
    if ev < 3:
        return None
    order = sorted(rows, key=lambda r: r[0])
    beta = 0.0
    # Breslow：按时间分组，风险集 S0/S1/S2 从后往前累加
    times = defaultdict(list)
    for t, e, x in order:
        times[t].append((e, x))
    keys = sorted(times)
    risk = {}
    s0 = s1 = s2 = 0.0
    for t in reversed(keys):
        for e, x in times[t]:
            ex = math.exp(beta * x)
            s0 += ex
            s1 += x * ex
            s2 += x * x * ex
        risk[t] = (s0, s1, s2)
    for _ in range(200):
        g1 = H = 0.0
        for t in keys:
            S0, S1, S2 = risk[t]
            xs = [x for e, x in times[t] if e == 1]
            d = len(xs)
            if d == 0:
                continue
            mu = S1 / S0
            g1 += sum(xs) - d * mu
            H += d * (S2 / S0 - mu * mu)           # 信息矩阵 = -二阶导
        if H <= 0:
            return None
        step = g1 / H
        beta += step
        if abs(step) < 1e-9:
            se = 1.0 / math.sqrt(H)
            return beta, se, z2p(beta / se), n, ev
        # 更新风险集（beta 变了）
        risk = {}
        s0 = s1 = s2 = 0.0
        for t in reversed(keys):
            for e, x in times[t]:
                ex = math.exp(beta * x)
                s0 += ex
                s1 += x * ex
                s2 += x * x * ex
            risk[t] = (s0, s1, s2)
    return None


def load_cox(path, time_col, event_col, filt=None, zscore=True):
    rows = []
    vals = []
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if filt and not filt(r):
            continue
        try:
            t = float(r[time_col]); e = float(r[event_col]); x = float(r["SERPING1"])
        except (ValueError, TypeError, KeyError):
            continue
        if t <= 0:
            continue
        rows.append([t, int(e > 0), x])
        vals.append(x)
    if zscore and vals:
        m = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))
        rows = [(t, e, (x - m) / sd) for t, e, x in rows]
    return rows


def report(label, rows):
    out = cox(rows)
    if not out:
        print(f"{label}: 事件数不足，无法拟合")
        return
    b, se, p, n, ev = out
    hr = math.exp(b)
    lo, hi = math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)
    print(f"{label}: HR={hr:.3f} 95%CI {lo:.3f}-{hi:.3f} P={p:.4g} (n={n}, events={ev})")


print("=" * 72)
print("GSE71187 (China, OS, Agilent) — survival cohort = 'Cancer survival'")
report("GSE71187 OS per SD",
       load_cox(DATA / "gse71187_serping1.tsv", "surv_year", "event",
                lambda r: "Cancer survival" in (r.get("tissue") or "")))

print("GSE143985 (Japan, DFS, U133Plus2) — whole-tissue arrays only")
report("GSE143985 DFS per SD",
       load_cox(DATA / "gse143985_serping1.tsv", "dfs_time", "dfs_event",
                lambda r: re.match(r"^ColonCancer \d+$", r.get("title") or "")))

print("GSE192667 (Japan, OS, RNA-seq TPM)")
rows = []
for r in csv.DictReader(open(DATA / "gse192667_serping1.tsv", encoding="utf-8"), delimiter="\t"):
    try:
        t = float(r["os"]); x = float(r["SERPING1"])
    except (ValueError, TypeError):
        continue
    rows.append([t, int((r.get("outcome") or "").strip().lower() == "dead"), x])
m = sum(r[2] for r in rows) / len(rows)
sd = math.sqrt(sum((r[2] - m) ** 2 for r in rows) / (len(rows) - 1))
report("GSE192667 OS per SD", [(t, e, (x - m) / sd) for t, e, x in rows])

print("=" * 72)
print("SELF-TEST 求解器：GSE14333 DFS 应为 HR=1.537 (95%CI 1.163-2.031, P=0.0025, n=226, events=50)")
raw = []
for r in csv.DictReader(open(DATA / "gse14333_serping1.tsv", encoding="utf-8"), delimiter="\t"):
    try:
        t = float(r["dfs_time"]); c = float(r["dfs_cens"]); x = float(r["SERPING1"])
    except (ValueError, TypeError):
        continue
    if t > 0:
        raw.append([t, c, x])
m = sum(r[2] for r in raw) / len(raw)
sd = math.sqrt(sum((r[2] - m) ** 2 for r in raw) / (len(raw) - 1))
for pol, lab in [(1, "dfs_cens==1 记为事件"), (0, "dfs_cens==0 记为事件")]:
    rows = [(t, int(c == pol), (x - m) / sd) for t, c, x in raw]
    report(f"  [{lab}]", rows)

print("=" * 72)
print("GSE143985 MSI-H vs MSS (Mann-Whitney, tie-corrected normal approx)")
grp = defaultdict(list)
for r in csv.DictReader(open(DATA / "gse143985_serping1.tsv", encoding="utf-8"), delimiter="\t"):
    if not re.match(r"^ColonCancer \d+$", r.get("title") or ""):
        continue
    ms = (r.get("msi_status") or "").upper()
    try:
        x = float(r["SERPING1"])
    except (ValueError, TypeError):
        continue
    if re.search(r"MSI[_ -]?H|MSI-HIGH|MSI HIGH", ms):
        grp["H"].append(x)
    elif re.search(r"MSS|MSI[_ -]?L", ms):
        grp["L"].append(x)
a, b = grp["H"], grp["L"]
if len(a) > 1 and len(b) > 1:
    allv = a + b
    ranks = sorted(range(len(allv)), key=lambda i: allv[i])
    rank_of = [0.0] * len(allv)
    i = 0
    while i < len(ranks):
        j = i
        while j + 1 < len(ranks) and allv[ranks[j + 1]] == allv[ranks[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            rank_of[ranks[k]] = avg
        i = j + 1
    n1, n2 = len(a), len(b)
    R1 = sum(rank_of[i] for i in range(n1))
    U = R1 - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2.0
    tie = sum(t ** 3 - t for t in [sum(1 for v in allv if v == x) for x in set(allv)])
    N = len(allv)
    sd_u = math.sqrt(n1 * n2 / 12.0 * ((N + 1) - tie / (N * (N - 1))))
    z = (U - mu) / sd_u
    print(f"  MSI-H n={n1} mean={sum(a)/n1:.3f} vs MSS n={n2} mean={sum(b)/n2:.3f} "
          f"U={U:.1f} z={z:.3f} P={z2p(z):.4g}")
else:
    print(f"  分组样本不足 (H={len(a)}, L={len(b)}) — msi_status 取值见 tsv")
    print("  distinct msi_status:", sorted({(r.get("msi_status") or "").strip() for r in
                                            csv.DictReader(open(DATA / "gse143985_serping1.tsv",
                                                                encoding="utf-8"), delimiter="\t")}))
