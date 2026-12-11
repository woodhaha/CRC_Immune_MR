#!/usr/bin/env python3
"""R3 M3: GSE159216 患者聚类稳健 Cox；R3 m6: GSE39582 纯肿瘤 dMMR 对比。"""
import json, gzip, csv, math
from collections import Counter
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from scipy import stats
from pathlib import Path
ROOT = Path(r"F:\Researching\CRC_Immune_MR")
DATA = ROOT / "03_Analysis/data"
GEO = ROOT / "02_Data/GEO"
led = []
def rec(k, v): led.append((k, str(v))); print(f"{k} = {v}")

# ---- GSE159216 ----
cj = json.load(open(GEO / "GSE159216/gse159216_clinical.json", encoding="utf-8"))
rec("json_type", type(cj).__name__)
# normalize to list of dict
if isinstance(cj, dict):
    # maybe {gsm: {...}} or {"samples":[...]}
    if "samples" in cj: recs = cj["samples"]
    else: recs = [dict(v, gsm=k) if isinstance(v, dict) else {"gsm": k, "val": v} for k, v in cj.items()]
else:
    recs = cj
rec("n_recs", len(recs))
rec("rec0_keys", list(recs[0].keys())[:25] if recs and isinstance(recs[0], dict) else "n/a")
# find patient field
pfield = None
for k in (recs[0].keys() if isinstance(recs[0], dict) else []):
    if "patient" in k.lower(): pfield = k; break
rec("patient_field", pfield)
g = pd.read_csv(DATA / "gse159216_serping1.tsv", sep="\t")
if pfield:
    pmap = {str(r.get("gsm") or r.get("sample") or r.get("geo_accession")).strip('"'): r[pfield] for r in recs}
    g["patient"] = g["gsm"].map(pmap)
    rec("n_patients", g["patient"].nunique())
    g["z"] = (g["serping1"] - g["serping1"].mean()) / g["serping1"].std(ddof=1)
    for tcol, ecol, lab in (("os_time", "os_event", "OS"), ("css_time", "css_event", "CSS")):
        dd = g[[tcol, ecol, "z", "patient"]].dropna()
        # Round 3 R3m3: t>=0 — zero-time deaths ARE events (60_ convention; t>0 dropped GSM4823126)
        dd = dd[dd[tcol] >= 0]
        try:
            cph = CoxPHFitter().fit(dd, tcol, ecol, cluster_col="patient", robust=True)
            hr = math.exp(cph.params_["z"]); ci = [math.exp(x) for x in cph.confidence_intervals_.loc["z"].values]
            p = cph.summary.loc["z", "p"]
            rec(f"GSE159216_{lab}_cluster", f"n={len(dd)} patients={dd['patient'].nunique()} HR={hr:.3f} CI={ci[0]:.3f}-{ci[1]:.3f} P={p:.4g}")
        except Exception as e:
            rec(f"GSE159216_{lab}_cluster", f"failed {type(e).__name__}: {e}")

# ---- GSE39582 tumor-only dMMR ----
src = {}
with gzip.open(GEO / "GSE39582_series_matrix.txt.gz", "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            gsms = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
        if line.startswith("!Sample_source_name_ch1"):
            vals = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
            src = dict(zip(gsms, vals))
rec("GSE39582_source_counts", dict(Counter(src.values())))
gc = pd.read_csv(DATA / "gse39582_serping1_clinical.tsv", sep="\t")
gc["SERPING1"] = pd.to_numeric(gc["SERPING1"], errors="coerce")
gc["tissue"] = gc["sample"].map(src)
tum = gc[~gc["tissue"].str.contains("non tumoral|normal", case=False, na=False)]
rec("GSE39582_tumor_n", len(tum))
for lab, df in (("all", gc), ("tumor_only", tum)):
    d = df[df["mmr"].astype(str).str.contains("dMMR", case=False, na=False)]["SERPING1"].dropna()
    p = df[df["mmr"].astype(str).str.contains("pMMR", case=False, na=False)]["SERPING1"].dropna()
    u = stats.mannwhitneyu(d, p, alternative="two-sided")
    rec(f"GSE39582_dMMR_{lab}", f"dMMR n={len(d)} med={d.median():.3f} pMMR n={len(p)} med={p.median():.3f} MWU_P={u.pvalue:.3g}")

(ROOT / "_qa/reviewers_round1_numbers2.tsv").write_text("metric\tvalue\n" + "\n".join(f"{k}\t{v}" for k, v in led) + "\n", encoding="utf-8")
print("done")