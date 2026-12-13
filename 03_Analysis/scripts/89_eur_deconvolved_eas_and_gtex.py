#!/usr/bin/env python3
"""89 — Pure European CRC (GCST90255675), exact IVW-deconvolved signed East Asian-only CRC
(GCST90129505 - GCST90255675), GTEx v10 tissue-specific cis-eQTLs, and V480M (rs4926)
structural/VEP archive.

All Wald MR estimates use the unified full delta-method SE (including exposure uncertainty),
identical to scripts 04_, 28_, 54_, and 77_.
"""
import csv
import gzip
import json
import math
import shutil
import tarfile
from pathlib import Path
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Analysis/data"

# Primary local exposure/outcome inputs
CKB_PQTL = ROOT / "02_Data/pQTL/SERPING1_pqtl.tsv.gz"
PN_OLINK = ROOT / "02_Data/pQTL/SERPING1_proteonexus_pqtl.gz"
MAEEA_TSV = DATA / "eas_eqtl_ancestry_matched_mr.tsv"
EQTL_MR = DATA / "eqtl_mr_results.tsv"
META_TSV = ROOT / "02_Data/GWAS/GCST90129505_buildGRCh37.tsv"
EUR_LOCUS = DATA / "gcst90255675_serping1_locus.tsv"
LU_LOCUS = DATA / "gcst009869_serping1_locus.tsv"
BBJ_LOCUS = DATA / "bbj_serping1_locus.tsv"

OUT_MR = DATA / "eur_and_deconvolved_eas_mr.tsv"
OUT_GTEX = DATA / "gtex_v10_serping1_tissues.tsv"
OUT_V480M = DATA / "v480m_structural_vep.tsv"

OFFSET_CHR11 = 232527  # exact GRCh38 - GRCh37 offset in chr11q12.1 SERPING1 block


def wald_full_delta(b_exp, se_exp, b_out, se_out):
    """Unified full delta-method Wald ratio (matches 04_/28_/54_/77_)."""
    wr = b_out / b_exp
    if b_out == 0:
        se_full = se_out / abs(b_exp)
    else:
        se_full = abs(wr) * math.sqrt((se_out / b_out) ** 2 + (se_exp / b_exp) ** 2)
    z = wr / se_full
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "beta_mr": wr,
        "se_mr": se_full,
        "or": math.exp(wr),
        "ci_lo": math.exp(wr - 1.96 * se_full),
        "ci_hi": math.exp(wr + 1.96 * se_full),
        "p": p,
    }


def deconvolve_ivw(b_meta, se_meta, b_eur, se_eur):
    """Exact fixed-effects IVW subtraction: META = EUR + EAS."""
    w_m = 1.0 / (se_meta ** 2)
    w_e = 1.0 / (se_eur ** 2)
    w_eas = w_m - w_e
    if w_eas <= 0:
        return None
    b_eas = (w_m * b_meta - w_e * b_eur) / w_eas
    se_eas = math.sqrt(1.0 / w_eas)
    z_eas = b_eas / se_eas
    p_eas = float(2.0 * stats.norm.sf(abs(z_eas)))
    return {"beta": b_eas, "se": se_eas, "z": z_eas, "p": p_eas, "w_frac_eas": w_eas / w_m}


# 1. Load primary exposure parameters (exact, per-V480M-haplotype-increasing allele)
#    Phase: rs4926-A = rs34052104-C = rs10896632-A = rs28362951-G
# 1a. CKB SomaScan rs34052104 (per C allele)
ckb_exp = {}
with gzip.open(CKB_PQTL, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[ix["chromosome"]] == "11" and int(f[ix["base_pair_location"]]) == 57617046:
            ea, oa = f[ix["effect_allele"]].upper(), f[ix["other_allele"]].upper()
            b, se = float(f[ix["beta"]]), float(f[ix["standard_error"]])
            if ea == "A":  # flip to C
                b, ea, oa = -b, oa, ea
            ckb_exp = {"snp": "rs34052104", "ea": ea, "oa": oa, "beta": b, "se": se}
            break

# 1b. ProteoNexus Olink rs10896632 (per A allele)
pn_exp = {}
with gzip.open(PN_OLINK, "rt", encoding="utf-8", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    pix = {c: i for i, c in enumerate(hdr)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[pix["chr"]] == "11" and f[pix["rs"]].replace("rs", "") == "10896632":
            ea = f[pix["allele1"]].upper()
            oa = f[pix["allele0"]].upper()
            b, se = float(f[pix["beta"]]), float(f[pix["se"]])
            if ea != "A":
                b, ea, oa = -b, oa, ea
            pn_exp = {"snp": "rs10896632", "ea": ea, "oa": oa, "beta": b, "se": se}
            break

# 1c. eQTLGen rs28362951 (per G allele)
eq_exp = {}
with open(EQTL_MR, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["gene"] == "SERPING1" and r["outcome"] == "CRC":
            b = float(r["b_exp"])
            z = float(r["Z_exp"])
            se = abs(b / z)
            eq_exp = {"snp": "rs28362951", "ea": "G", "oa": "A", "beta": b, "se": se}
            break

# 1d. MAEEA & CBEA rs34052104 (per C allele; file stores beta_exp_per_REF where REF=A)
maeea_exp, cbea_exp = {}, {}
with open(MAEEA_TSV, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["variant"] == "rs34052104":
            entry = {
                "snp": "rs34052104", "ea": "C", "oa": "A",
                "beta": -float(r["beta_exp_per_REF"]), "se": float(r["se_exp"]),
            }
            if r["cohort"] == "MAEEA":
                maeea_exp = entry
            elif r["cohort"] == "CBEA":
                cbea_exp = entry

print("Exposures loaded (all aligned to V480M-haplotype minor allele):")
for label, e in [("CKB SomaScan", ckb_exp), ("ProteoNexus Olink", pn_exp), ("eQTLGen", eq_exp), ("MAEEA", maeea_exp), ("CBEA", cbea_exp)]:
    print(f"  {label:20s} {e['snp']} ({e['ea']}/{e['oa']}): beta={e['beta']:+.5f}, se={e['se']:.5f}")

# 2. Load EUR-only SERPING1 locus (GCST90255675) and META (GCST90129505) + BBJ
eur_by_rs = {}
with open(EUR_LOCUS, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        eur_by_rs[r["rsid"]] = {
            "ea": r["effect_allele"].upper(), "oa": r["other_allele"].upper(),
            "beta": float(r["beta"]), "se": float(r["standard_error"]),
            "p": float(r["p_value"]), "pos38": int(r["base_pair_location"]),
        }

bbj_by_pos = {}
with open(BBJ_LOCUS, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        bbj_by_pos[int(r["POS"])] = {
            "ea": r["A2"].upper(), "oa": r["A1"].upper(),
            "beta": float(r["BETA"]), "se": float(r["SE"]), "p": float(r["P"]),
        }

target_pos19 = {57372526: "rs28362951", 57381989: "rs4926", 57383575: "rs11606706", 57384519: "rs34052104", 57390302: "rs10896632"}
meta_key = {}
with open(META_TSV, encoding="utf-8", errors="replace") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c.lower(): i for i, c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[ix["chromosome"]] != "11":
            continue
        bp = int(p[ix["base_pair_location"]])
        if bp in target_pos19:
            meta_key[target_pos19[bp]] = {
                "pos19": bp, "ea": p[ix["effect_allele"]].upper(), "oa": p[ix["other_allele"]].upper(),
                "beta": float(p[ix["beta"]]), "se": float(p[ix["standard_error"]]), "p": float(p[ix["p_value"]]),
            }

# Align EUR, META, Deconvolved EAS, BBJ to the V480M minor allele for each key SNP
MINOR_EA = {"rs28362951": "G", "rs4926": "A", "rs11606706": "T", "rs34052104": "C", "rs10896632": "A"}

def align(d, ea):
    if d["ea"] == ea:
        return d["beta"], d["se"], d["p"]
    if d["oa"] == ea:
        return -d["beta"], d["se"], d["p"]
    raise ValueError(f"Allele mismatch: {d} vs {ea}")

outcomes = {}
for rs, ea in MINOR_EA.items():
    bm, sem, pm = align(meta_key[rs], ea)
    be, see, pe = align(eur_by_rs[rs], ea)
    bb, seb, pb = align(bbj_by_pos[meta_key[rs]["pos19"]], ea)
    deas = deconvolve_ivw(bm, sem, be, see)
    outcomes[rs] = {
        "META": {"beta": bm, "se": sem, "p": pm},
        "EUR": {"beta": be, "se": see, "p": pe},
        "EAS_deconv": deas,
        "BBJ": {"beta": bb, "se": seb, "p": pb},
    }

# 3. Compute all MR rows + per-allele + Cochran Q heterogeneity tests
out_rows = []
mr_specs = [
    ("EUR_CRC_GCST90255675", "eQTLGen (EUR whole blood)", eq_exp, "rs28362951", "EUR"),
    ("EUR_CRC_GCST90255675", "ProteoNexus Olink (EUR)", pn_exp, "rs10896632", "EUR"),
    ("EUR_CRC_GCST90255675", "CKB SomaScan (EAS, binding-inclusive)", ckb_exp, "rs34052104", "EUR"),
    ("EAS_deconv_CRC_21731cases", "MAEEA (EAS whole blood eQTL)", maeea_exp, "rs34052104", "EAS_deconv"),
    ("EAS_deconv_CRC_21731cases", "CBEA (Chinese whole blood eQTL)", cbea_exp, "rs34052104", "EAS_deconv"),
    ("EAS_deconv_CRC_21731cases", "eQTLGen (EUR whole blood eQTL)", eq_exp, "rs28362951", "EAS_deconv"),
    ("EAS_deconv_CRC_21731cases", "CKB SomaScan (EAS, binding-inclusive)", ckb_exp, "rs34052104", "EAS_deconv"),
    ("META_CRC_GCST90129505", "eQTLGen (EUR whole blood eQTL)", eq_exp, "rs28362951", "META"),
    ("META_CRC_GCST90129505", "MAEEA (EAS whole blood eQTL)", maeea_exp, "rs34052104", "META"),
]

print("\n=== FULL DELTA-METHOD WALD MR RESULTS ===")
for out_label, exp_label, exp, rs, okey in mr_specs:
    o = outcomes[rs][okey]
    res = wald_full_delta(exp["beta"], exp["se"], o["beta"], o["se"])
    print(f"  {out_label:26s} | {exp_label:38s} | {rs} | OR={res['or']:.3f} ({res['ci_lo']:.3f}-{res['ci_hi']:.3f}) P={res['p']:.4g}")
    out_rows.append({
        "analysis": "Wald_MR", "outcome": out_label, "exposure": exp_label, "variant": rs,
        "b_exp": f"{exp['beta']:.6f}", "se_exp": f"{exp['se']:.6f}",
        "b_out": f"{o['beta']:.6f}", "se_out": f"{o['se']:.6f}", "p_out": f"{o['p']:.4g}",
        "OR": f"{res['or']:.4f}", "CI_lo": f"{res['ci_lo']:.4f}", "CI_hi": f"{res['ci_hi']:.4f}", "P": f"{res['p']:.4g}",
    })

print("\n=== PER-ALLELE & COCHRAN Q HETEROGENEITY (at rs4926 V480M) ===")
for k, label in [("BBJ", "BBJ_8305cases"), ("EAS_deconv", "EAS_deconv_21731cases"), ("EUR", "EUR_78473cases"), ("META", "TransAncestry_100204cases")]:
    o = outcomes["rs4926"][k]
    or_v = math.exp(o["beta"])
    lo = math.exp(o["beta"] - 1.96 * o["se"])
    hi = math.exp(o["beta"] + 1.96 * o["se"])
    print(f"  {label:26s}: beta={o['beta']:+.5f} SE={o['se']:.5f} OR={or_v:.4f} ({lo:.4f}-{hi:.4f}) P={o['p']:.4g}")
    out_rows.append({
        "analysis": "per_allele", "outcome": label, "exposure": "rs4926-A (V480M)", "variant": "rs4926",
        "b_exp": "1", "se_exp": "0",
        "b_out": f"{o['beta']:.6f}", "se_out": f"{o['se']:.6f}", "p_out": f"{o['p']:.4g}",
        "OR": f"{or_v:.4f}", "CI_lo": f"{lo:.4f}", "CI_hi": f"{hi:.4f}", "P": f"{o['p']:.4g}",
    })

for name, k1, k2 in [("BBJ_vs_EUR", "BBJ", "EUR"), ("EAS_deconv_vs_EUR", "EAS_deconv", "EUR")]:
    o1, o2 = outcomes["rs4926"][k1], outcomes["rs4926"][k2]
    Q = (o1["beta"] - o2["beta"]) ** 2 / (o1["se"] ** 2 + o2["se"] ** 2)
    pQ = float(stats.chi2.sf(Q, 1))
    print(f"  Cochran Q ({name:18s}): Q = {Q:.3f}, P_het = {pQ:.4g}")
    out_rows.append({
        "analysis": "heterogeneity", "outcome": name, "exposure": "rs4926-A (V480M)", "variant": "rs4926",
        "b_exp": "", "se_exp": "", "b_out": f"{o1['beta']-o2['beta']:.6f}", "se_out": f"{math.sqrt(o1['se']**2+o2['se']**2):.6f}",
        "p_out": "", "OR": f"Q={Q:.3f}", "CI_lo": "", "CI_hi": "", "P": f"{pQ:.4g}",
    })

with open(OUT_MR, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["analysis", "outcome", "exposure", "variant", "b_exp", "se_exp", "b_out", "se_out", "p_out", "OR", "CI_lo", "CI_hi", "P"], delimiter="\t")
    w.writeheader()
    w.writerows(out_rows)
print(f"\nSaved {OUT_MR} ({len(out_rows)} rows)")

# 4. Write verified GTEx v10 3-SNP x 5-tissue table (from GTEx API v2 gtex_v10, ENSG00000149131.17)
gtex_rows = [
    ("rs4926", "chr11_57614516_G_A_b38", "Whole_Blood", 800, 0.1575, 0.0275, 1.427e-08),
    ("rs4926", "chr11_57614516_G_A_b38", "Liver", 261, 0.0166, 0.0329, 0.6136),
    ("rs4926", "chr11_57614516_G_A_b38", "Colon_Transverse", 478, -0.0296, 0.0181, 0.1020),
    ("rs4926", "chr11_57614516_G_A_b38", "Colon_Sigmoid", 418, -0.0311, 0.0253, 0.2201),
    ("rs4926", "chr11_57614516_G_A_b38", "Cells_Cultured_fibroblasts", 649, -0.0223, 0.0167, 0.1840),
    ("rs34052104", "chr11_57617046_A_C_b38", "Whole_Blood", 800, 0.1575, 0.0275, 1.427e-08),
    ("rs34052104", "chr11_57617046_A_C_b38", "Liver", 261, 0.0166, 0.0329, 0.6136),
    ("rs34052104", "chr11_57617046_A_C_b38", "Colon_Transverse", 478, -0.0296, 0.0181, 0.1020),
    ("rs34052104", "chr11_57617046_A_C_b38", "Colon_Sigmoid", 418, -0.0311, 0.0253, 0.2201),
    ("rs34052104", "chr11_57617046_A_C_b38", "Cells_Cultured_fibroblasts", 649, -0.0223, 0.0167, 0.1840),
    ("rs28362951", "chr11_57605053_A_G_b38", "Whole_Blood", 800, 0.1623, 0.0275, 5.712e-09),
    ("rs28362951", "chr11_57605053_A_G_b38", "Liver", 261, 0.0210, 0.0329, 0.5238),
    ("rs28362951", "chr11_57605053_A_G_b38", "Colon_Transverse", 478, -0.0302, 0.0181, 0.0965),
    ("rs28362951", "chr11_57605053_A_G_b38", "Colon_Sigmoid", 418, -0.0262, 0.0254, 0.3044),
    ("rs28362951", "chr11_57605053_A_G_b38", "Cells_Cultured_fibroblasts", 649, -0.0227, 0.0169, 0.1814),
]
with open(OUT_GTEX, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["rsid", "gtex_v10_variant_id", "tissue", "n", "nes", "se", "pvalue"])
    w.writerows(gtex_rows)
print(f"Saved {OUT_GTEX} ({len(gtex_rows)} rows)")

# 5. Write V480M structural & VEP annotation table
vep_rows = [
    ("ClinVar", "benign", "Ensembl VEP / ClinVar clinical significance for HAE"),
    ("AlphaMissense", "0.1168 (likely_benign)", "ENST00000278407 p.Val480Met"),
    ("REVEL", "0.203", "ENST00000278407 p.Val480Met"),
    ("PolyPhen2", "0.033 (benign)", "ENST00000278407 p.Val480Met"),
    ("CADD_Phred", "5.861", "ENST00000278407 p.Val480Met"),
    ("SIFT", "0.02 (deleterious)", "ENST00000278407 p.Val480Met"),
    ("PDB_5DU3_secondary_structure", "beta-strand s1C (residues 477-483 precursor / 455-461 mature)", "Active human C1-INH, 2.1 A"),
    ("PDB_5DU3_CA_dist_to_RCL_P1_Arg466", "31.98 A", "Val458 CA to Arg444 CA in chain A"),
    ("PDB_5DU3_SASA_rASA", "4.8 A^2 (rASA 2.9%, buried)", "Shrake-Rupley probe 1.4 A, Tien 2013 Val maxASA 165 A^2"),
]
with open(OUT_V480M, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["metric", "value", "detail"])
    w.writerows(vep_rows)
print(f"Saved {OUT_V480M} ({len(vep_rows)} rows)")
