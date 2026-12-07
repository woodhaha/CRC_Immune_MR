#!/usr/bin/env python3
"""East Asian SERPING1 clinical validation: GSE143985 (Japan DFS+MSI), GSE71187 (China OS), GSE192667 (Japan OS RNA-seq).
Matches manuscript approach: continuous Cox per SD + Mann-Whitney MSI.

GSE192667 input (not redistributed): download GSE192667_RAW.tar + the SOFT
samples.txt from GEO (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE192667)
and place under C:/Users/woodh/Documents/crc_eas_datasets/ (or edit IN_* paths below).
"""
import gzip, csv, io, tarfile, re, os
from collections import Counter
import numpy as np
import pandas as pd
from scipy import stats
from lifelines import CoxPHFitter

GEO = "02_Data/GEO"
OUT = "03_Analysis/data"
os.makedirs(OUT, exist_ok=True)


def read_series_matrix(fn):
    """Return (sample_ids, [dict of characteristics per sample], expression rows dict, titles)."""
    sample_ids, char_lines, exp, titles = [], [], {}, []
    with gzip.open(fn, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Sample_geo_accession"):
                sample_ids = [s.strip('"') for s in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [s.strip('"') for s in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_lines.append(line)
            elif line.startswith("!series_matrix_table_begin"):
                break
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > 1:
                exp[p[0].strip('"')] = [v.strip('"') for v in p[1:]]
    # parse characteristics
    cols = [l.split("\t")[1:] for l in char_lines]
    fields = [{} for _ in sample_ids]
    for col in cols:
        for i, v in enumerate(col):
            v = v.strip('"')
            if ": " in v:
                k, val = v.split(": ", 1)
                fields[i][k] = val
    return sample_ids, fields, exp, titles


def cox(df, time_col, event_col, expr_col, label):
    d = df[[time_col, event_col, expr_col]].copy()
    d[time_col] = pd.to_numeric(d[time_col], errors="coerce")
    d[event_col] = pd.to_numeric(d[event_col], errors="coerce")
    d[expr_col] = pd.to_numeric(d[expr_col], errors="coerce")
    d = d.dropna()
    d["expr_z"] = (d[expr_col] - d[expr_col].mean()) / d[expr_col].std()
    n_events = int(d[event_col].sum())
    if len(d) < 10 or n_events < 3:
        print(f"[{label}] n={len(d)} events={n_events} -> too few for Cox, skip")
        return d
    cph = CoxPHFitter()
    cph.fit(d[[time_col, event_col, "expr_z"]], duration_col=time_col, event_col=event_col)
    hr = np.exp(cph.params_["expr_z"])
    ci = np.exp(cph.confidence_intervals_.loc["expr_z"].values)
    p = cph.summary.loc["expr_z", "p"]
    print(f"[{label}] Cox per SD: HR={hr:.3f} 95%CI {ci[0]:.3f}-{ci[1]:.3f} P={p:.4g}  (n={len(d)}, events={n_events})")
    return d


def mwu(a, b, label):
    a = pd.to_numeric(a, errors="coerce").dropna()
    b = pd.to_numeric(b, errors="coerce").dropna()
    if len(a) < 2 or len(b) < 2:
        print(f"[{label}] MWU n too small ({len(a)} vs {len(b)}), skip")
        return
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    print(f"[{label}] MWU: {a.mean():.3f} vs {b.mean():.3f} (n={len(a)} vs {len(b)}) P={p:.4g}")


# ============ GSE143985 (Japan, DFS + MSI, U133Plus2) ============
print("=" * 70)
print("GSE143985 (Japan, National Defense Medical College)")
sids, fields, exp, titles = read_series_matrix(f"{GEO}/GSE143985_series_matrix.txt.gz")
serp = exp.get("200986_at")
rows = []
for s, t, fld, v in zip(sids, titles, fields, serp):
    rows.append((s, t, fld.get("dfs_time", ""), fld.get("dfs_event", ""), fld.get("msi_status", ""),
                 fld.get("Stage", ""), v))
g1 = pd.DataFrame(rows, columns=["sample", "title", "dfs_time", "dfs_event", "msi_status", "stage", "SERPING1"])
g1.to_csv(f"{OUT}/gse143985_serping1.tsv", sep="\t", index=False)
print("samples (arrays):", len(g1), "| msi_status:", dict(Counter(g1["msi_status"])))
# dedup: 3 patients (035/053/063) each have whole + LCM-B + LCM-F arrays; keep whole tissue only
g1 = g1[g1["title"].str.match(r"^ColonCancer \d+$", na=False)].copy()
print("after dedup (whole tissue only):", len(g1))
cox(g1, "dfs_time", "dfs_event", "SERPING1", "GSE143985 DFS")
msi_h = g1[g1["msi_status"].str.upper().str.contains("MSI_H|MSI-H|MSI-HIGH", na=False)]["SERPING1"]
mss = g1[g1["msi_status"].str.upper().str.contains("MSS|MSI_L", na=False)]["SERPING1"]
mwu(msi_h, mss, "GSE143985 MSI-H vs MSS")

# ============ GSE71187 (China, OS, Agilent) ============
print("=" * 70)
print("GSE71187 (China, Zhejiang Univ. et al.)")
sids, fields, exp, titles = read_series_matrix(f"{GEO}/GSE71187_series_matrix.txt.gz")
serp = exp.get("A_23_P139123")
rows = []
for s, fld, v in zip(sids, fields, serp):
    rows.append((s, fld.get("tissue", ""), fld.get("survival (year)", ""),
                 fld.get("events (death = 1, alive = 0)", ""), v))
g7 = pd.DataFrame(rows, columns=["sample", "tissue", "surv_year", "event", "SERPING1"])
g7.to_csv(f"{OUT}/gse71187_serping1.tsv", sep="\t", index=False)
print("tissue:", dict(Counter(g7["tissue"])))
# survival cohort = "Cancer survival tissue"
g7s = g7[g7["tissue"].str.contains("Cancer survival", na=False)].copy()
print("survival cohort n:", len(g7s), "| events:", g7s["event"].value_counts().to_dict())
cox(g7s, "surv_year", "event", "SERPING1", "GSE71187 OS (China)")

# ============ GSE192667 (Japan, OS, RNA-seq) ============
print("=" * 70)
print("GSE192667 (Japan, TMDU RNA-seq)")
SERPING1_ENSG = "ENSG00000149131"
# parse samples.txt (SOFT) for GSM -> os + outcome
gsm_os = {}
with open("C:/Users/woodh/Documents/crc_eas_datasets/GSE192667_samples.txt", encoding="utf-8", errors="replace") as f:
    cur = None
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("^SAMPLE"):
            cur = line.split("= ")[1].strip()
            gsm_os[cur] = {}
        elif cur and line.startswith("!Sample_characteristics_ch1"):
            if "overall survival" in line:
                gsm_os[cur]["os"] = line.split(": ", 1)[1].strip()
            elif "outcome" in line:
                gsm_os[cur]["outcome"] = line.split(": ", 1)[1].strip()
# extract TPM from tar
rows = []
tar = tarfile.open("C:/Users/woodh/Documents/crc_eas_datasets/GSE192667_RAW.tar")
for m in tar.getmembers():
    if "TPM" not in m.name:
        continue
    gsm = m.name.split("_")[0]
    data = tar.extractfile(m).read()
    txt = gzip.decompress(data).decode("utf-8", errors="replace")
    val = None
    for line in txt.splitlines()[1:]:
        if line.startswith(SERPING1_ENSG):
            val = line.split("\t")[1]
            break
    d = gsm_os.get(gsm, {})
    rows.append((gsm, d.get("os", ""), d.get("outcome", ""), val))
g9 = pd.DataFrame(rows, columns=["gsm", "os", "outcome", "SERPING1"])
g9["event"] = (g9["outcome"].str.lower() == "dead").astype(int)
g9.to_csv(f"{OUT}/gse192667_serping1.tsv", sep="\t", index=False)
print("samples with TPM:", len(g9), "| SERPING1 found:", g9["SERPING1"].notna().sum(),
      "| OS present:", g9["os"].ne("").sum(), "| events:", g9["event"].sum())
cox(g9, "os", "event", "SERPING1", "GSE192667 OS (Japan)")

print("=" * 70)
print("DONE")
