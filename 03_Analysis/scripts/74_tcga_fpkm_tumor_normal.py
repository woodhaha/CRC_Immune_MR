"""Fig4c provenance: TCGA COAD/READ SERPING1 tumor-vs-normal (HTSeq-FPKM).

Source: GDC TCGA-COAD（落盘 TSV 仅含 COAD，无 READ）, Gene Expression Quantification,
        workflow.type = "HTSeq - FPKM" (NOT STAR counts, NOT RSEM z).
        SERPING1 rows aggregated by gene_name; sample_type Tumor vs Solid Tissue Normal.

The tsv (03_Analysis/data/serping1_tumor_normal.tsv) was extracted by a TCGAbiolinks
GDCquery(workflow.type="HTSeq - FPKM") pipeline; this script verifies it and documents
the quantification. The survival/MSI layers use cBioPortal RNA-seq v2 (RSEM z, scripts
10/11), a DIFFERENT quantification -- see Methods.

Recompute + assert against manuscript (Round 2 patient-level dedup): 456 patients/41 normal,
median 21.55 vs 30.37, log2FC -0.49, MWU P 1.36e-4. The deposited TSV's 478 tumor rows carry
_RepNNN aliquot replicates for 13 patients (22 excess rows); analysis unit = patient (aliquot mean).
Provenance of the TSV: TCGAbiolinks GDC session archived in 03_Analysis/logs_tcga.txt;
87_ is a reference re-extraction (different schema), not the byte-identical producer.
"""
import csv, math, statistics as st

rows = list(csv.DictReader(open("03_Analysis/data/serping1_tumor_normal.tsv", encoding="utf-8"), delimiter="\t"))
# Round 2 R3M3: 478 tumor rows include _RepNNN aliquot replicates of 13 patients
# (456 unique patients). Analysis unit = patient: average aliquots per patient.
by_pat = {}
for r in rows:
    if r["group"] == "Tumor":
        by_pat.setdefault(r["sample"][:12], []).append(float(r["SERPING1_FPKM"]))
t = [sum(v) / len(v) for v in by_pat.values()]
n = [float(r["SERPING1_FPKM"]) for r in rows if r["group"] == "Normal"]
t_all = [float(r["SERPING1_FPKM"]) for r in rows if r["group"] == "Tumor"]
mt, mn = st.median(t), st.median(n)

def mwu(x, y):
    xs = sorted(x + y); rx = {}
    for i, v in enumerate(xs): rx.setdefault(v, []).append(i + 1)
    rk = lambda v: sum(rx[v]) / len(rx[v])
    R1 = sum(rk(v) for v in x); n1, n2 = len(x), len(y)
    U1 = R1 - n1 * (n1 + 1) / 2; mU = n1 * n2 / 2; sU = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    z = (U1 - mU) / sU
    return z, 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))

z, p = mwu(t, n)
log2fc = math.log2(mt / mn)
print(f"patient-level tumor n={len(t)} median={mt:.2f} | normal n={len(n)} median={mn:.2f} | log2FC={log2fc:.2f} | MWU z={z:.3f} p={p:.3g}")
assert len(t) == 456 and len(n) == 41, "patient counts drift"
assert len(by_pat) == 456 and sum(1 for v in by_pat.values() if len(v) > 1) == 13
assert abs(mt - 21.55) < 0.01 and abs(mn - 30.37) < 0.01, "median drift"
assert abs(log2fc - (-0.49)) < 0.01, "log2FC drift"
assert abs(p - 1.36e-4) < 1e-5, "P drift"
# provenance: the deposited all-row values must still reproduce the pre-dedup history
za, pa = mwu(t_all, n)
assert len(t_all) == 478 and abs(st.median(t_all) - 20.99) < 0.01 and abs(pa - 8.42e-5) < 1e-5

# Exact within-patient matched tumor-vs-normal Wilcoxon signed-rank check (41/41 normal patients)
from scipy import stats as _sp_stats
by_nor = {}
for r in rows:
    if r["group"] == "Normal":
        by_nor.setdefault(r["sample"][:12], []).append(float(r["SERPING1_FPKM"]))
paired_ids = sorted(set(by_pat) & set(by_nor))
pt = [sum(by_pat[p]) / len(by_pat[p]) for p in paired_ids]
pn = [sum(by_nor[p]) / len(by_nor[p]) for p in paired_ids]
_, wp = _sp_stats.wilcoxon(pt, pn)
p_down = sum(a < b for a, b in zip(pt, pn))
p_log2fc = math.log2(st.median(pt) / st.median(pn))
assert len(paired_ids) == 41 and p_down == 25 and abs(wp - 0.03042) < 1e-4
print(f"matched paired n={len(paired_ids)} med_T={st.median(pt):.2f} vs med_N={st.median(pn):.2f} log2FC={p_log2fc:.2f} down={p_down}/{len(paired_ids)} Wilcoxon P={wp:.4g}")
print("OK -- matches manuscript (456 patients/41, 21.55 vs 30.37, log2FC -0.49, P=1.4e-4; 41 matched pairs P=0.0304)")
