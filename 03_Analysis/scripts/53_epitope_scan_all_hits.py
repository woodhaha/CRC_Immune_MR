from pathlib import Path
#!/usr/bin/env python3
"""53 — Scan every pQTL-derived claim in the manuscript against the mass-spec verdict.

Suhre et al. Nat Genet 2025 re-measured 1,980 plasma proteins by mass spectrometry
(Proteograph/Tarkin, n=1,256) and scored the cis-pQTLs reported by deCODE SomaScan
(ST9, 319 pQTLs) and UKB-PPP Olink (ST10, 392 pQTLs) against peptide-level data.
  Tarkin.PepScore > 0.8  -> peptides track genotype -> real abundance QTL
  Tarkin.PepScore < 0.2  -> peptides do not track    -> epitope (binding) artifact

For each gene our manuscript used as a pQTL instrument we report:
  * whether MS assayed the protein at all (ST1)
  * whether MS found a CIS lead for it (ST1: lead SNP on the protein's own chromosome
    and inside +/-1 Mb of the gene) -- a trans lead means no cis abundance signal
  * the PepScore, and the MS beta/p at the exact affinity-proteomics lead variant (ST9/ST10)

Writes 03_Analysis/data/serping1_epitope_scan.tsv.
"""
import csv, gzip, os

import openpyxl

PROJ = str(Path(__file__).resolve().parents[2])
XLSX = f"{PROJ}/02_Data/external/suhre2025_ms_pqtl/41588_2025_2413_MOESM10_ESM.xlsx"
MR = f"{PROJ}/03_Analysis/data/mr_results.tsv"
FULL = f"{PROJ}/03_Analysis/data/full_proteome_mr_results.tsv"
OUT = f"{PROJ}/03_Analysis/data/epitope_scan_ms_verdict.tsv"

# ---- genes the manuscript reports a pQTL MR estimate for -----------------
def read_tsv(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd)
        return hdr, [r for r in rd if r]

def find(h, *names, default=None):
    for i, c in enumerate(h):
        if c.lower().strip() in names:
            return i
    return default


hdr, rows = read_tsv(MR)
print("mr_results.tsv cols:", hdr)
gi = find(hdr, "gene", "genesymbol", "gene_symbol", default=0)
pi = find(hdr, "p", "pval", "p_value", "wald_p", default=7)
oi = find(hdr, "outcome", "trait")

paper = {}
for r in rows:
    if oi is not None and r[oi].strip().upper() not in ("CC", "CRC", "COLORECTAL"):
        continue                                     # CRC outcome only
    try:
        paper[r[gi]] = float(r[pi])
    except (ValueError, IndexError):
        continue
nominal = sorted([g for g, p in paper.items() if p < 0.05], key=lambda g: paper[g])
print(f"genes tested (CRC): {len(paper)}   nominal p<0.05: {len(nominal)} -> {nominal}")

# proteome-wide top hits (ALDH2 etc.); file is gene/aptamer/variant/beta/se/p/OR/fdr
top_prot = []
if os.path.exists(FULL):
    h2, r2 = read_tsv(FULL)
    g2 = find(h2, "gene", "target", default=0)
    p2 = find(h2, "p", "pval", "p_value", default=5)
    vals = []
    for r in r2:
        try:
            vals.append((r[g2], float(r[p2])))
        except (ValueError, IndexError):
            continue
    vals.sort(key=lambda t: t[1])
    top_prot = [g for g, p in vals[:12] if p < 0.05]
    print(f"proteome-wide top nominal: {top_prot}")

# ---- load the MS tables --------------------------------------------------
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)


def sheet(name):
    rws = [[("" if c is None else str(c)) for c in r] for r in wb[name].iter_rows(values_only=True)]
    hdr = rws[2]
    return hdr, rws[3:]


st1h, st1 = sheet("ST1")
st9h, st9 = sheet("ST9")
st10h, st10 = sheet("ST10")


def col(h, *want):
    for w in want:
        for i, c in enumerate(h):
            if c.strip().lower() == w.lower():
                return i
    return None


# ST1: gene_name, its own chr/start/end, lead SNP CHR/POS
g1 = col(st1h, "gene_name")
c1, s1, e1 = col(st1h, "chr", "chr.1"), col(st1h, "start"), col(st1h, "end")
# duplicated 'chr' header -> take the 2nd occurrence for gene coords
idxs = [i for i, c in enumerate(st1h) if c.strip().lower() in ("chr", "chr.1")]
gc = idxs[1] if len(idxs) > 1 else c1
gs, ge = s1, e1
lc, lp = col(st1h, "CHR"), col(st1h, "POS")
p1 = col(st1h, "P")
ms_assayed, ms_cis = {}, {}
for r in st1:
    if g1 is None or g1 >= len(r):
        continue
    gene = r[g1].strip().upper()
    if not gene:
        continue
    ms_assayed[gene] = True
    try:
        lead_chr, lead_pos = int(float(r[lc])), float(r[lp])
        gen_chr, gs_, ge_ = int(float(r[gc])), float(r[gs]), float(r[ge])
        ms_cis[gene] = (lead_chr == gen_chr) and (gs_ - 1_000_000 <= lead_pos <= ge_ + 1_000_000)
    except (ValueError, IndexError):
        ms_cis[gene] = None

# ST9 / ST10 per-gene PepScore
pep = {}
for h, rows_, lab in ((st9h, st9, "deCODE SomaScan"), (st10h, st10, "UKB-PPP Olink")):
    gg = col(h, "gene  (prot.)", "Assay Target")
    ps = col(h, "Tarkin.PepScore")
    tb = col(h, "Tarkin.PROTanno.BETA")
    tp = col(h, "Tarkin.PROTanno.P")
    vv = col(h, "variant", "rsID")
    for r in rows_:
        gene = r[gg].strip().upper() if gg is not None and gg < len(r) else ""
        if not gene:
            continue
        pep.setdefault(gene, []).append(dict(
            platform=lab, variant=r[vv] if vv is not None else "",
            ms_pepscore=r[ps] if ps is not None else "",
            ms_beta=r[tb] if tb is not None else "", ms_p=r[tp] if tp is not None else ""))
wb.close()
print(f"MS-assayed proteins: {len(ms_assayed)}   with affinity-pQTL evaluation: {len(pep)}")

# ---- report -------------------------------------------------------------
watch = list(dict.fromkeys(nominal[:40] + top_prot + ["ALDH2", "C8G", "CFHR4", "SERPING1"]))
out = []
print(f"\n{'gene':<12}{'paper p':>10}  {'MS assay':<9}{'MS cis lead':<12}{'platform / PepScore / MS p at same variant'}")
for g in watch:
    p = paper.get(g)
    a = "yes" if ms_assayed.get(g.upper()) else "NO"
    cis = {True: "cis", False: "TRANS only", None: "?"}.get(ms_cis.get(g.upper()), "-")
    entries = pep.get(g.upper(), [])
    tag = "; ".join(f"{e['platform'].split()[-1]} Pep={e['ms_pepscore']} p={e['ms_p'][:8]}" for e in entries) or "not evaluated"
    print(f"{g:<12}{(f'{p:.2e}' if p else '-'):>10}  {a:<9}{cis:<12}{tag}")
    out.append(dict(gene=g, paper_p=p, ms_assayed=a, ms_lead=cis, ms_eval=tag))

with open(OUT, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["gene", "paper_p", "ms_assayed", "ms_lead", "ms_eval"], delimiter="\t")
    w.writeheader(); w.writerows(out)
print(f"\n-> {OUT}  ({len(out)} rows)")
