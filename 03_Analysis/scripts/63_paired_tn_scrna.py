#!/usr/bin/env python3
"""患者级配对：同一位病人的肿瘤 vs 癌旁 SERPING1 阳性率（GSE178341）。

为什么必须做这个：61_ 的全细胞池化对比（6.60% vs 3.52%）把「细胞」当统计单位，
既受病人间变异干扰，也和 bulk 的「每样本平均表达」不是同一个量。
配对设计把病人间变异消掉，才回答「同一个肿瘤里 SERPING1 阳性细胞是不是更多」。

输出 03_Analysis/data/gse178341_paired_tn.tsv：
  每病人一行（n_tumor / n_normal / pct_tumor / pct_normal / delta），
  末尾附 Wilcoxon signed-rank（阳性率差、log 比值）+ 组成限制版（仅上皮、仅巨噬）。

门槛：两层各 >=30 细胞才纳入该病人的该层，否则该病人被剔除并计数说明。
ponytail: 不做加权混合，配对就是配对。
"""
import gzip, csv
import numpy as np
from scipy.stats import wilcoxon, ttest_rel

DATA, GEO = "03_Analysis/data/", "02_Data/GEO/"
MIN_PER_LAYER = 30

expr = {}
for line in open(DATA + "gse178341_serping1_cells.tsv"):
    c, v = line.rstrip("\n").split("\t")
    if c != "cellID":
        expr[c] = float(v)

comp = {}
with gzip.open(GEO + "GSE178341_cluster.csv.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
    ic, it = hdr.index("sampleID"), hdr.index("clMidwayPr")
    for line in fh:
        pp = line.rstrip("\n").split(",")
        if len(pp) > it:
            comp[pp[ic]] = pp[it]

# PID + SPECIMEN_TYPE（顺带看看 SPECIMEN_TYPE 到底有哪几种取值）
pat, spec = {}, {}
vals = set()
with gzip.open(GEO + "GSE178341_metatables.csv.gz", "rt") as fh:
    for r in csv.DictReader(fh):
        cid = r["cellID"]
        if cid not in pat:
            pat[cid] = (r.get("PID") or "").strip()
            spec[cid] = (r.get("SPECIMEN_TYPE") or "").strip()
            vals.add(spec[cid])
print("SPECIMEN_TYPE values seen:", sorted(vals))

cells = [c for c in comp if pat.get(c) and spec.get(c)]
print("usable cells: %d" % len(cells))


def per_patient(restrict_comp=None):
    """-> list of dicts, one per patient with enough cells in BOTH layers."""
    agg = {}
    for c in cells:
        if restrict_comp and comp[c] != restrict_comp:
            continue
        key = (pat[c], spec[c])
        a = agg.setdefault(key, [0, 0])
        a[0] += 1
        a[1] += expr.get(c, 0.0) > 0
    pats = {}
    for (pid, stype), (n, pos) in agg.items():
        pats.setdefault(pid, {})[stype] = (n, pos)
    rows = []
    for pid, d in sorted(pats.items()):
        if "T" not in d or "N" not in d:
            continue
        nt, pt = d["T"]; nn, pn = d["N"]
        if nt < MIN_PER_LAYER or nn < MIN_PER_LAYER:
            continue
        rows.append(dict(pid=pid, n_tumor=nt, n_normal=nn,
                         pct_tumor=round(100.0 * pt / nt, 4),
                         pct_normal=round(100.0 * pn / nn, 4),
                         delta=round(100.0 * pt / nt - 100.0 * pn / nn, 4),
                         pos_tumor=pt, pos_normal=pn))
    return rows


def report(tag, rows):
    if not rows:
        print("%-22s no patients qualified" % tag)
        return rows
    t = np.array([r["pct_tumor"] for r in rows])
    n = np.array([r["pct_normal"] for r in rows])
    d = t - n
    p_w = wilcoxon(t, n, alternative="two-sided").pvalue
    p_t = ttest_rel(t, n).pvalue if len(rows) > 2 else float("nan")
    print("%-22s n_patients=%3d  median tumour %.2f%% vs normal %.2f%%  "
          "median delta %+.2f pp  Wilcoxon P=%.3g  paired-t P=%.3g  tumour>normal in %d/%d"
          % (tag, len(rows), np.median(t), np.median(n), np.median(d), p_w, p_t,
             int((d > 0).sum()), len(rows)))
    return rows


layers = [("all cells", None), ("Epi", "Epi"), ("Macro", "Macro"), ("Fibro", "Fibro")]
out = []
for tag, cn in layers:
    rows = per_patient(cn)
    for r in rows:
        r["layer"] = tag
    report(tag, rows)
    out.extend(rows)

FIELDS = ["layer", "pid", "n_tumor", "n_normal", "pct_tumor", "pct_normal",
          "delta", "pos_tumor", "pos_normal"]
with open(DATA + "gse178341_paired_tn.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(out)
print("wrote gse178341_paired_tn.tsv (%d rows across %d layers)"
      % (len(out), len(layers)))
