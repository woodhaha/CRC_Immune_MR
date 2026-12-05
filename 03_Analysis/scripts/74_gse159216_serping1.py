#!/usr/bin/env python3
"""GSE159216 (n=283 CRC liver metastases, HTA-2.0) — SERPING1 表达 × 临床终点。

数据源（全部现算，不手打）：
  02_Data/GEO/GSE159216/GSE159216_series_matrix.txt.gz  (转录簇级表达矩阵)
  02_Data/GEO/GSE159216/gse159216_clinical.json          (临床注释，74 脚本的兄弟提取)
SERPING1 = 转录簇 TC11000467.hg.1（GPL17586 注释 NM_000062 // SERPING1，chr11:57,364,860-57,382,326）。

结论（2026-11-29 复算）：
  * LMS 亚型间 SERPING1 强差异（Kruskal P=3.9e-15），LMS5 最高(中位 10.11)、LMS3 最低(8.58)。
  * 生存方向与「SERPING1=预后差」相反：60mo OS HR=0.845 (0.696-1.025) P=0.087，
    CSS HR=0.830 (0.679-1.016) P=0.071 —— 均 NS 但方向为保护。
  * R 状态：SERPING1 在 R0（完整切除，预后好）高于 R1/R2（P=0.019）—— 也是保护方向。
  * 同步/异时肝转移：NS (P=0.215)。
即：肝转移队列不支持「SERPING1 高 = 预后差」，但 SERPING1 随 LMS 亚型强变化（真实生物学信号）。
"""
import csv
import gzip
import json
import os

import numpy as np
from scipy import stats
from lifelines import CoxPHFitter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "03_Analysis", "data")
GEO = os.path.join(ROOT, "02_Data", "GEO", "GSE159216")
SERP_TC = "TC11000467.hg.1"


def load_serp():
    serp, gsms = None, []
    with gzip.open(os.path.join(GEO, "GSE159216_series_matrix.txt.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                break
        for line in fh:
            if line.startswith('"' + SERP_TC + '"'):
                serp = [float(x.strip('"')) for x in line.rstrip("\n").split("\t")[1:]]
                break
    assert serp is not None and len(serp) == len(gsms) == 283
    return gsms, serp


def _ts(t, s):
    try:
        return float(t), int(float(s))
    except (ValueError, TypeError):
        return None, None


def main():
    gsms, serp = load_serp()
    clin = json.load(open(os.path.join(GEO, "gse159216_clinical.json"), encoding="utf-8"))
    assert len(clin) == 283

    rows = []
    for i in range(283):
        r = dict(clin[i])
        r["serp"] = serp[i]
        r["os_t"], r["os_s"] = _ts(r.get("60 months overall survival, time"),
                                   r.get("60 months overall survival, status"))
        r["cs_t"], r["cs_s"] = _ts(r.get("60 months cancer-specific survival, time"),
                                   r.get("60 months cancer-specific survival, status"))
        rows.append(r)

    # 落盘：gsm, serp, lms, r_status, sync, os_t, os_s, cs_t, cs_s
    out = os.path.join(DATA, "gse159216_serping1.tsv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gsm", "serping1", "lms", "r_status", "synchronous",
                    "os_time", "os_event", "css_time", "css_event"])
        for i, r in enumerate(rows):
            w.writerow([gsms[i], f"{r['serp']:.4f}",
                        r.get("lms from random forest prediction model", "NA"),
                        r.get("r status liver", "NA"),
                        r.get("synchronous liver metastases", "NA"),
                        r["os_t"] if r["os_t"] is not None else "",
                        r["os_s"] if r["os_s"] is not None else "",
                        r["cs_t"] if r["cs_t"] is not None else "",
                        r["cs_s"] if r["cs_s"] is not None else ""])
    print(f"saved {out}")

    vals = np.array([r["serp"] for r in rows])
    z = (vals - vals.mean()) / vals.std(ddof=1)

    def cox(name, t, e, x):
        import pandas as pd
        df = pd.DataFrame({"t": t, "e": e, "x": x}).dropna()
        df = df[df["t"] >= 0]
        cph = CoxPHFitter().fit(df[["t", "e", "x"]], "t", "e")
        hr = float(np.exp(cph.params_["x"]))
        p = float(cph.summary.loc["x", "p"])
        ci = np.exp(cph.confidence_intervals_.loc["x"].values)
        print(f"{name}: n={len(df)} events={int(df['e'].sum())} HR={hr:.3f} "
              f"(95%CI {ci[0]:.3f}-{ci[1]:.3f}) P={p:.3g}")

    os_ok = [(r["os_t"], r["os_s"], z[i]) for i, r in enumerate(rows) if r["os_t"] is not None]
    cs_ok = [(r["cs_t"], r["cs_s"], z[i]) for i, r in enumerate(rows) if r["cs_t"] is not None]
    cox("60mo OS  (per-SD SERPING1)", *[np.array(x) for x in zip(*os_ok)])
    cox("60mo CSS (per-SD SERPING1)", *[np.array(x) for x in zip(*cs_ok)])

    lms = {}
    for r in rows:
        l = r.get("lms from random forest prediction model", "NA")
        if l.startswith("LMS"):
            lms.setdefault(l, []).append(r["serp"])
    groups = [lms[k] for k in sorted(lms)]
    H, p = stats.kruskal(*groups)
    print(f"LMS subtypes: Kruskal-Wallis H={H:.2f} P={p:.3g}")
    for k in sorted(lms):
        print(f"   {k}: n={len(lms[k])} median={np.median(lms[k]):.2f}")

    r0 = [r["serp"] for r in rows if r.get("r status liver") == "R0"]
    r12 = [r["serp"] for r in rows if r.get("r status liver") in ("R1", "R2")]
    if r0 and r12:
        U, p = stats.mannwhitneyu(r0, r12)
        print(f"R status: R0 n={len(r0)} median={np.median(r0):.2f} vs R1/R2 "
              f"n={len(r12)} median={np.median(r12):.2f} | MWU P={p:.3g}")

    sy = [r["serp"] for r in rows if r.get("synchronous liver metastases") == "Yes"]
    me = [r["serp"] for r in rows if r.get("synchronous liver metastases") == "No"]
    if sy and me:
        U, p = stats.mannwhitneyu(sy, me)
        print(f"Synchronous: Yes n={len(sy)} median={np.median(sy):.2f} vs No "
              f"n={len(me)} median={np.median(me):.2f} | MWU P={p:.3g}")


if __name__ == "__main__":
    main()
