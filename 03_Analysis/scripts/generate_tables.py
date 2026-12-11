#!/usr/bin/env python3
"""Generate manuscript tables (Table 2, Table 3, S1, S2, S3) from existing TSV data."""
import csv, os

DATA = "03_Analysis/data"
RES = "autoresearch/experiments/h4-complement-msi/results/complement_msi.tsv"
OUTDIR = "04_Manuscript"

def fmt_p(p):
    try:
        p = float(p)
    except (TypeError, ValueError):
        return "—"
    if p < 0.001:
        return f"{p:.1e}".replace("e-0", "e-").replace("e-", "×10⁻") + ""
    return f"{p:.3f}"

def fmt_or(o):
    try:
        return f"{float(o):.3f}"
    except (TypeError, ValueError):
        return "—"

def fmt_f(f):
    try:
        return f"{float(f):.0f}"
    except (TypeError, ValueError):
        return "—"

# ---------- load data ----------
def load_mr(path):
    """dict gene -> (OR, pval) for CRC outcome only."""
    d = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["outcome"] == "CRC":
                d[r["gene"]] = (float(r["OR"]), float(r["pval"]))
    return d

def load_f(path, key="gene", fcol="F"):
    d = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d[r[key]] = float(r[fcol])
    return d

pqtl_mr = load_mr(f"{DATA}/mr_results.tsv")
eqtl_mr = load_mr(f"{DATA}/eqtl_mr_results.tsv")
pqtl_f = load_f(f"{DATA}/immune_cis_pqtl_instruments_gene.tsv", "gene", "F")
eqtl_f = load_f(f"{DATA}/eqtl_mr_results.tsv", "gene", "F")  # F col present in eqtl file

# ---------- Table 3: complement cascade-wide ----------
COMPLEMENT_CLASS = {
    "C1QA": "Activator", "C1QB": "Activator", "C1QC": "Activator", "C1QBP": "Receptor",
    "C1R": "Activator", "C1S": "Activator", "C1RL": "Activator",
    "MBL2": "Activator", "FCN1": "Activator", "FCN2": "Activator", "FCN3": "Activator",
    "MASP1": "Activator", "MASP2": "Activator", "COLEC11": "Activator",
    "C2": "Activator", "C3": "Activator", "C4A": "Activator", "C4B": "Activator",
    "C5": "Activator", "C6": "Activator", "C7": "Activator",
    "C8A": "Activator", "C8B": "Activator", "C8G": "Activator", "C9": "Activator",
    "CFB": "Activator", "CFD": "Activator", "CFP": "Activator",
    "SERPING1": "Inhibitor",
    "CFH": "Inhibitor", "CFHR1": "Inhibitor", "CFHR2": "Inhibitor",
    "CFHR3": "Inhibitor", "CFHR4": "Inhibitor", "CFHR5": "Inhibitor",
    "CFI": "Inhibitor", "C4BPA": "Inhibitor", "C4BPB": "Inhibitor",
    "CD46": "Inhibitor", "CD55": "Inhibitor", "CD59": "Inhibitor",
    "CR1": "Inhibitor", "CR2": "Inhibitor", "VTN": "Inhibitor", "CLU": "Inhibitor",
    "C3AR1": "Receptor", "C5AR1": "Receptor", "C5AR2": "Receptor",
}
comp = sorted(COMPLEMENT_CLASS.items())
cls_map = {}
N_PQTL = sum(1 for g, _ in comp if g in pqtl_mr)
N_EQTL = sum(1 for g, _ in comp if g in eqtl_mr)
bonf_pq = 0.05 / N_PQTL
bonf_eq = 0.05 / N_EQTL

lines = []
lines.append(f"## Table 3. Complement cascade-wide Mendelian randomization")
lines.append(f"")
lines.append(f"Cis-pQTL and cis-eQTL Mendelian randomization across {len(comp)} complement genes (Bonferroni threshold: pQTL P < {bonf_pq:.2e}, eQTL P < {bonf_eq:.2e}). SERPING1 is the only gene with a Bonferroni-significant MR association.")
lines.append(f"")
lines.append(f"| Gene | Class | cis-pQTL F | pQTL OR (CRC) | pQTL P | cis-eQTL F | eQTL OR (CRC) | eQTL P |")
lines.append(f"|---|---|---|---|---|---|---|---|")
for g, c in comp:
    f_pq = fmt_f(pqtl_f.get(g)) if g in pqtl_mr else "—"
    o_pq = fmt_or(pqtl_mr[g][0]) if g in pqtl_mr else "—"
    p_pq = fmt_p(pqtl_mr[g][1]) if g in pqtl_mr else "—"
    f_eq = fmt_f(eqtl_f.get(g)) if g in eqtl_mr else "—"
    o_eq = fmt_or(eqtl_mr[g][0]) if g in eqtl_mr else "—"
    p_eq = fmt_p(eqtl_mr[g][1]) if g in eqtl_mr else "—"
    mark = " **" if (g in pqtl_mr and pqtl_mr[g][1] < bonf_pq) else ""
    lines.append(f"| {g}{mark} | {cls_map.get(c, c)} | {f_pq} | {o_pq} | {p_pq} | {f_eq} | {o_eq} | {p_eq} |")

table3 = "\n".join(lines)

# ---------- Table S1: full pQTL MR ----------
def full_table(path, label):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append(r)
    out = [f"## {label}", ""]
    out.append("| Gene | Outcome | SNP | OR | P | FDR |")
    out.append("|---|---|---|---|---|---|")
    for r in rows:
        out.append(f"| {r['gene']} | {r['outcome']} | {r.get('snp', r.get('SNP', ''))} | {fmt_or(r['OR'])} | {fmt_p(r['pval'])} | {fmt_p(r.get('fdr', ''))} |")
    return "\n".join(out)

table_s1 = full_table(f"{DATA}/mr_results.tsv", "Table S1. Full cis-pQTL Mendelian randomization results (168 immune genes × CRC and gastric cancer)")
table_s2 = full_table(f"{DATA}/eqtl_mr_results.tsv", "Table S2. Full cis-eQTL Mendelian randomization results (immune genes × CRC and gastric cancer)")

# ---------- Table S3: nominal significant ----------
nom = []
with open(f"{DATA}/cross_cancer_summary.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if float(r["CRC_p"]) < 0.05 or float(r["GC_p"]) < 0.05:
            nom.append(r)
nom.sort(key=lambda r: min(float(r["CRC_p"]), float(r["GC_p"])))
out = ["## Table S3. Nominally significant (P < 0.05) immune-gene MR associations", ""]
out.append("| Gene | CRC OR | CRC P | GC OR | GC P | Class |")
out.append("|---|---|---|---|---|---|")
import math
for r in nom:
    crc_or = f"{math.exp(float(r['CRC_beta'])):.3f}" if r['CRC_beta'] else "—"
    gc_or = f"{math.exp(float(r['GC_beta'])):.3f}" if r['GC_beta'] else "—"
    out.append(f"| {r['gene']} | {crc_or} | {fmt_p(r['CRC_p'])} | {gc_or} | {fmt_p(r['GC_p'])} | {r['class']} |")
table_s3 = "\n".join(out)

# ---------- Table 2: data sources (from manuscript Methods) ----------
table2 = """## Table 2. Data sources and study cohorts

| Dataset | Type | Sample size | Ancestry | Role |
|---|---|---|---|---|
| China Kadoorie Biobank (CKB) proteome atlas | pQTL (SomaScan v4.1) | 7,289 proteins, n = 3,965 | East Asian (Chinese) | Exposure (pQTL) |
| eQTLGen consortium | cis-eQTL (whole blood) | n = 31,684 | European | Exposure (eQTL) |
| BioBank Japan (BBJ) CRC | GWAS | 8,305 cases / 159,386 controls | East Asian (Japanese) | Outcome |
| BioBank Japan (BBJ) gastric cancer | GWAS | 7,921 cases | East Asian (Japanese) | Outcome |
| Cross-population CRC meta-GWAS (BBJ + UKB + FinnGen) | GWAS meta | 14,886 cases | Trans-ancestry | Sensitivity |
| ProteoNexus plasma pQTL | pQTL | 33,325 | European | Sensitivity |
| TCGA COAD/READ (cBioPortal) | Expression + clinical | n = 588 | European-mixed | Clinical validation |
| GSE39582 (Affymetrix U133Plus2) | Microarray + clinical | n = 579 | European | External validation |
| GSE178341 | scRNA-seq | 370,115 cells | — | Single-cell GRN (CellOracle) |"""

# ---------- write output ----------
os.makedirs(OUTDIR, exist_ok=True)
with open(f"{OUTDIR}/Supplementary_Tables.md", "w", encoding="utf-8") as fh:
    fh.write("# Supplementary Tables\n\n")
    fh.write(table_s1 + "\n\n")
    fh.write(table_s2 + "\n\n")
    fh.write(table_s3 + "\n\n")

with open(f"{OUTDIR}/_main_tables_generated.md", "w", encoding="utf-8") as fh:
    fh.write(table2 + "\n\n---\n\n" + table3 + "\n")

print("=== Table 2 (data sources) ===")
print(table2)
print()
print("=== Table 3 (complement cascade) — first 8 rows ===")
print("\n".join(table3.split("\n")[:12]))
print(f"... ({len(comp)} genes total; pQTL N={N_PQTL}, eQTL N={N_EQTL})")
print()
print("=== S1/S2/S3 written to Supplementary_Tables.md ===")
print(f"S1: {len(pqtl_mr)} genes; S2: {len(eqtl_mr)} genes; S3: {len(nom)} nominal hits")
