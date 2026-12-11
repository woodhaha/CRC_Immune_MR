"""Fig4c provenance: TCGA COAD/READ SERPING1 tumor-vs-normal (HTSeq-FPKM).

Source: GDC TCGA-COAD（落盘 TSV 仅含 COAD，无 READ）, Gene Expression Quantification,
        workflow.type = "HTSeq - FPKM" (NOT STAR counts, NOT RSEM z).
        SERPING1 rows aggregated by gene_name; sample_type Tumor vs Solid Tissue Normal.

The tsv (03_Analysis/data/serping1_tumor_normal.tsv) was extracted by a TCGAbiolinks
GDCquery(workflow.type="HTSeq - FPKM") pipeline; this script verifies it and documents
the quantification. The survival/MSI layers use cBioPortal RNA-seq v2 (RSEM z, scripts
10/11), a DIFFERENT quantification -- see Methods.

Recompute + assert against manuscript: median 20.99 vs 30.37, log2FC -0.53, MWU P 8.4e-5.
"""
import csv, math, statistics as st

rows = list(csv.DictReader(open("03_Analysis/data/serping1_tumor_normal.tsv", encoding="utf-8"), delimiter="\t"))
t = [float(r["SERPING1_FPKM"]) for r in rows if r["group"] == "Tumor"]
n = [float(r["SERPING1_FPKM"]) for r in rows if r["group"] == "Normal"]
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
print(f"tumor n={len(t)} median={mt:.2f} | normal n={len(n)} median={mn:.2f} | log2FC={log2fc:.2f} | MWU z={z:.3f} p={p:.3g}")
assert len(t) == 478 and len(n) == 41, "sample counts drift"
assert abs(mt - 20.99) < 0.01 and abs(mn - 30.37) < 0.01, "median drift"
assert abs(log2fc - (-0.53)) < 0.01, "log2FC drift"
assert abs(p - 8.4e-5) < 1e-5, "P drift"
print("OK -- matches manuscript (n=478/41, 20.99 vs 30.37, log2FC -0.53, P=8.4e-5)")
