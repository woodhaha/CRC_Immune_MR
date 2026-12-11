#!/usr/bin/env python3
"""Round 2 复核补算（R3M1/R3M3/R3m5/R3m6）：
A. TCGA tumor-vs-normal 按患者去重（_RepNNN 同患者多 aliquot → 患者均值；keep-first 敏感性）
B. GSE39582 纯肿瘤 OS Cox + 侧别 MWU（all-tissue 对照验证口径复现 1.066/0.036）
C. GSE159216 OS>0 行患者唯一性确认（聚类是否冗余）
D. 83_ 已知位点落在 SERPING1 窗口内的计数 + liftover 失败计数
输出 _qa/reviewers_round2_numbers.tsv
"""
import csv, gzip, math, json
from collections import Counter
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from lifelines import CoxPHFitter

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
DATA = ROOT / "03_Analysis/data"
GEO = ROOT / "02_Data/GEO"
led = []
def rec(k, v): led.append((k, str(v))); print(f"{k} = {v}")

def mwu(x, y):
    return stats.mannwhitneyu(x, y, alternative="two-sided").pvalue

# ---- A. TCGA dedup ----
rows = list(csv.DictReader(open(DATA / "serping1_tumor_normal.tsv", encoding="utf-8"), delimiter="\t"))
tum = [(r["sample"][:12], float(r["SERPING1_FPKM"])) for r in rows if r["group"] == "Tumor"]
nor = [float(r["SERPING1_FPKM"]) for r in rows if r["group"] == "Normal"]
by_pat = {}
for p, v in tum: by_pat.setdefault(p, []).append(v)
rec("TCGA_tumor_rows", len(tum)); rec("TCGA_unique_patients", len(by_pat))
rec("TCGA_patients_multi", sum(1 for v in by_pat.values() if len(v) > 1))
for rule, vals in (("mean", [float(np.mean(v)) for v in by_pat.values()]),
                   ("first", [v[0] for v in by_pat.values()]),
                   ("all478", [v for _, v in tum])):
    mt, mn = float(np.median(vals)), float(np.median(nor))
    l2 = math.log2(mt / mn); p = mwu(vals, nor)
    rec(f"TCGA_{rule}", f"n={len(vals)}/{len(nor)} med={mt:.2f}/{mn:.2f} log2FC={l2:.2f} MWU_P={p:.3g}")

# ---- B. GSE39582 tumor-only OS + sidedness ----
src = {}
with gzip.open(GEO / "GSE39582_series_matrix.txt.gz", "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsms = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
        if line.startswith("!Sample_source_name_ch1"):
            src = dict(zip(gsms, [v.strip('"') for v in line.rstrip().split("\t")[1:]])); break
gc = pd.read_csv(DATA / "gse39582_serping1_clinical.tsv", sep="\t")
gc["SERPING1"] = pd.to_numeric(gc["SERPING1"], errors="coerce")
gc["tissue"] = gc["sample"].map(src)
gc["is_tumor"] = ~gc["tissue"].str.contains("non tumoral|normal", case=False, na=False)
rec("GSE39582_tissue_counts", dict(Counter(gc["tissue"].fillna("NA"))))
for lab, df in (("all", gc), ("tumor_only", gc[gc["is_tumor"]])):
    d = df.dropna(subset=["SERPING1", "os_months", "os_event"]).copy()
    d = d[d["os_months"] >= 0]
    d["z"] = (d["SERPING1"] - d["SERPING1"].mean()) / d["SERPING1"].std(ddof=1)
    cph = CoxPHFitter().fit(d[["os_months", "os_event", "z"]], "os_months", "os_event")
    hr = math.exp(cph.params_["z"]); ci = [math.exp(x) for x in cph.confidence_intervals_.loc["z"].values]
    rec(f"GSE39582_OS_{lab}", f"n={len(d)} events={int(d['os_event'].sum())} HR={hr:.3f} CI={ci[0]:.3f}-{ci[1]:.3f} P={cph.summary.loc['z','p']:.3g}")
    a = df.loc[df["location"].str.contains("proximal", case=False, na=False), "SERPING1"].dropna()
    b = df.loc[df["location"].str.contains("distal", case=False, na=False), "SERPING1"].dropna()
    rec(f"GSE39582_sided_{lab}", f"right n={len(a)} med={a.median():.2f} vs left n={len(b)} med={b.median():.2f} MWU_P={mwu(a,b):.3g}")
    rec(f"GSE39582_location_values_{lab}", dict(Counter(df["location"].fillna("NA"))))

# ---- C. GSE159216 patient uniqueness ----
cj = json.load(open(GEO / "GSE159216/gse159216_clinical.json", encoding="utf-8"))
recs = cj["samples"] if isinstance(cj, dict) and "samples" in cj else (
    [dict(v, gsm=k) if isinstance(v, dict) else {"gsm": k, "val": v} for k, v in cj.items()] if isinstance(cj, dict) else cj)
pfield = next((k for k in recs[0].keys() if "patient" in k.lower()), None)
pmap = {str(r.get("gsm") or r.get("sample") or r.get("geo_accession")).strip('"'): r[pfield] for r in recs}
g = pd.read_csv(DATA / "gse159216_serping1.tsv", sep="\t")
g["patient"] = g["gsm"].map(pmap)
os_rows = g[g["os_time"].notna() & (g["os_time"] > 0)]
rec("GSE159216_rows", len(g)); rec("GSE159216_patients_all", g["patient"].nunique())
rec("GSE159216_OS_rows", len(os_rows)); rec("GSE159216_OS_patients", os_rows["patient"].nunique())
rec("GSE159216_OS_unique", len(os_rows) == os_rows["patient"].nunique())

# ---- D. 83_ known loci in-window + liftover failures ----
import importlib.util
spec = importlib.util.spec_from_file_location("s83", ROOT / "03_Analysis/scripts/83_lu_samechrom_window_null.py")
# do NOT exec 83_ (full scan); parse KNOWN_HG19 literal instead
txt = (ROOT / "03_Analysis/scripts/83_lu_samechrom_window_null.py").read_text(encoding="utf-8")
ns = {}
start = txt.index("KNOWN_HG19 = {"); end = txt.index("}", start) + 1
exec(txt[start:end], ns)
known = ns["KNOWN_HG19"]
from pyliftover import LiftOver
lo = LiftOver(str(ROOT / "02_Data/GWAS/hg19ToHg38.over.chain.gz"))
n_loci = sum(len(v) for v in known.values()); fails = 0; in_win = []
for ch, poss in known.items():
    for p in poss:
        r = lo.convert_coordinate(f"chr{ch}", p)
        if not r: fails += 1; continue
        if str(ch) == "11" and 57_350_000 <= r[0][1] <= 57_850_000: in_win.append((ch, p, r[0][1]))
rec("KNOWN_loci_total", n_loci); rec("KNOWN_liftover_failures", fails)
rec("KNOWN_in_SERPING1_window", len(in_win)); rec("KNOWN_in_window_detail", in_win)
assert fails == 0, "liftover failures must be surfaced, not silently dropped"
# 70_ 清单的 chr11:57350000/57605000 是 SERPING1 窗口锚点（非报告位点）→ 28 报告位点 + 2 冗余锚点
rec("KNOWN_reported_loci", n_loci - len(in_win))

# ---- E. OS DL meta（GSE39582 换纯肿瘤值，取代 84_ 旧 meta）----
hrs = {"TCGA": (1.153, 0.043), "GSE39582_tumor_only": (1.031, 0.682),
       "GSE71187": (1.458, 0.072), "GSE192667": (0.928, 0.56)}
yi, vi = [], []
for k, (hr, p) in hrs.items():
    y = math.log(hr); se = abs(y) / stats.norm.isf(p / 2)
    yi.append(y); vi.append(se ** 2)
y = np.array(yi); v = np.array(vi); w = 1 / v
fe = (w * y).sum() / w.sum(); Q = float((w * (y - fe) ** 2).sum()); df = len(y) - 1
tau2 = max(0.0, (Q - df) / (w.sum() - (w ** 2).sum() / w.sum()))
wr = 1 / (v + tau2); pooled = float((wr * y).sum() / wr.sum()); se_p = math.sqrt(1 / wr.sum())
I2 = max(0.0, (Q - df) / Q) * 100
rec("OS_meta_DL_tumor_only", f"HR={math.exp(pooled):.3f} CI={math.exp(pooled-1.96*se_p):.3f}-{math.exp(pooled+1.96*se_p):.3f} P={2*stats.norm.sf(abs(pooled/se_p)):.3f} I2={I2:.0f}% tau2={tau2:.4f} Q={Q:.2f}")

(ROOT / "_qa/reviewers_round2_numbers.tsv").write_text("metric\tvalue\n" + "\n".join(f"{k}\t{v}" for k, v in led) + "\n", encoding="utf-8")
print("done")
