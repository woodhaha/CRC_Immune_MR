#!/usr/bin/env python3
"""90_proteome_epitope_audit_and_power.py

Two generalizable methodological audits using already-archived local outputs:
1. Proteome-wide gene-level mass-spectrometry (Suhre et al., Nat Genet 2025, ST9)
   epitope-artifact audit across all 916 unique CKB proteins (988 aptamers) with valid
   CRC MR estimates, plus distinct multi-aptamer sign-discordance rate.
   Note: This is a gene-level SomaScan ST9 lookup (distinct from variant-level LD
   verification performed exhaustively at SERPING1).
2. Analytical statistical power and 95% equivalence bounds for per-allele rs4926 (V480M)
   across BBJ (8,305 cases), IVW-deconvolved East Asians (21,731 cases, overlapping BBJ),
   and pure Europeans (GCST90255675, 78,473 cases), read directly from
   eur_and_deconvolved_eas_mr.tsv and serping1_haplotype_audit.tsv.

Outputs:
  03_Analysis/data/proteome_ms_epitope_audit.tsv
  03_Analysis/data/rs4926_power_equivalence.tsv
"""
import csv
import math
from collections import defaultdict
from pathlib import Path

import openpyxl
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Analysis" / "data"
XLSX = ROOT / "02_Data" / "external" / "suhre2025_ms_pqtl" / "41588_2025_2413_MOESM10_ESM.xlsx"


def load_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run_proteome_epitope_audit():
    fp = load_tsv(DATA / "full_proteome_mr_results.tsv")
    # Deduplicate by (protein, aptamer) keeping lowest pval if duplicate aptamer entries exist
    by_prot_apt = defaultdict(dict)
    for r in fp:
        p, a = r["protein"].strip(), r["aptamer"].strip()
        if a not in by_prot_apt[p] or float(r["pval"]) < float(by_prot_apt[p][a]["pval"]):
            by_prot_apt[p][a] = r

    unique_proteins = sorted(by_prot_apt.keys())
    multi_prot = {p: list(d.values()) for p, d in by_prot_apt.items() if len(d) > 1}
    opp_prot = {
        p: rs for p, rs in multi_prot.items()
        if len({1 if float(r["b_mr"]) > 0 else -1 for r in rs}) > 1
    }
    nom_proteins = {r["protein"].strip().upper() for r in fp if float(r["pval"]) < 0.05}

    # Load Suhre et al. 2025 ST9 (SomaScan)
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
    rows = [[("" if c is None else str(c)) for c in r] for r in wb["ST9"].iter_rows(values_only=True)]
    wb.close()
    hdr = [h.strip() for h in rows[2]]

    st9_by_gene = defaultdict(list)
    for r in rows[3:]:
        d = dict(zip(hdr, r))
        g = d.get("gene  (prot.)", "").strip().upper()
        if g:
            st9_by_gene[g].append(d)

    out_rows = []
    counts = {
        "all": {"lt02": 0, "mid": 0, "ge08": 0, "unscored": 0},
        "nom": {"lt02": 0, "mid": 0, "ge08": 0, "unscored": 0},
        "non_nom": {"lt02": 0, "mid": 0, "ge08": 0, "unscored": 0},
    }

    for p in unique_proteins:
        g = p.upper()
        apts = list(by_prot_apt[p].values())
        best = min(apts, key=lambda r: float(r["pval"]))
        is_nom = g in nom_proteins
        bucket = "nom" if is_nom else "non_nom"

        vals = [
            float(d["Tarkin.PepScore"])
            for d in st9_by_gene.get(g, [])
            if d.get("Tarkin.PepScore", "") not in ("", "NA", "None")
        ]
        pavs = sorted({
            d.get("MBRplus.PEPanno.PAVrsid", "").strip()
            for d in st9_by_gene.get(g, [])
            if d.get("MBRplus.PEPanno.PAVrsid", "").strip() not in ("", ".", "NA", "None")
        })

        if vals:
            mn = min(vals)
            if mn < 0.2:
                cls = "probable_epitope_lt0.2"
                counts["all"]["lt02"] += 1
                counts[bucket]["lt02"] += 1
            elif mn < 0.8:
                cls = "intermediate_0.2_to_0.8"
                counts["all"]["mid"] += 1
                counts[bucket]["mid"] += 1
            else:
                cls = "abundance_confident_ge0.8"
                counts["all"]["ge08"] += 1
                counts[bucket]["ge08"] += 1
            min_pep = f"{mn:.6f}"
        else:
            cls = "not_scored_in_ST9"
            counts["all"]["unscored"] += 1
            counts[bucket]["unscored"] += 1
            min_pep = ""

        out_rows.append({
            "protein": p,
            "n_distinct_aptamers": len(apts),
            "opposite_sign_aptamers": int(p in opp_prot),
            "best_aptamer": best["aptamer"],
            "best_OR": f"{float(best['OR']):.6f}",
            "best_pval": f"{float(best['pval']):.6e}",
            "best_fdr": f"{float(best['fdr']):.6f}",
            "nominal_p005": int(is_nom),
            "in_suhre_ST9": int(g in st9_by_gene),
            "min_ST9_PepScore": min_pep,
            "ST9_PAV_rsids": ";".join(pavs),
            "ST9_class": cls,
        })

    out_path = DATA / "proteome_ms_epitope_audit.tsv"
    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    n_all_sc = counts["all"]["lt02"] + counts["all"]["mid"] + counts["all"]["ge08"]
    n_nom_sc = counts["nom"]["lt02"] + counts["nom"]["mid"] + counts["nom"]["ge08"]
    n_non_sc = counts["non_nom"]["lt02"] + counts["non_nom"]["mid"] + counts["non_nom"]["ge08"]

    or_lt02, p_lt02 = stats.fisher_exact([
        [counts["nom"]["lt02"], n_nom_sc - counts["nom"]["lt02"]],
        [counts["non_nom"]["lt02"], n_non_sc - counts["non_nom"]["lt02"]],
    ])
    or_ge08, p_ge08 = stats.fisher_exact([
        [counts["nom"]["ge08"], n_nom_sc - counts["nom"]["ge08"]],
        [counts["non_nom"]["ge08"], n_non_sc - counts["non_nom"]["ge08"]],
    ])

    print("=== PROTEOME-WIDE MS EPITOPE AUDIT (gene-level Suhre 2025 ST9) ===")
    print(f"Total rows={len(fp)}, unique proteins={len(unique_proteins)}, nominal(P<0.05)={len(nom_proteins)}")
    print(f"Distinct multi-aptamer proteins={len(multi_prot)}, opposite-sign={len(opp_prot)} ({100*len(opp_prot)/len(multi_prot):.1f}%)")
    print(f"All CKB scored in ST9={n_all_sc}: <0.2={counts['all']['lt02']} ({100*counts['all']['lt02']/n_all_sc:.1f}%), "
          f"0.2-0.8={counts['all']['mid']} ({100*counts['all']['mid']/n_all_sc:.1f}%), "
          f">=0.8={counts['all']['ge08']} ({100*counts['all']['ge08']/n_all_sc:.1f}%)")
    print(f"Nominal CRC scored in ST9={n_nom_sc}: <0.2={counts['nom']['lt02']} ({100*counts['nom']['lt02']/n_nom_sc:.1f}%), "
          f"0.2-0.8={counts['nom']['mid']} ({100*counts['nom']['mid']/n_nom_sc:.1f}%), "
          f">=0.8={counts['nom']['ge08']} ({100*counts['nom']['ge08']/n_nom_sc:.1f}%)")
    print(f"Non-nominal scored in ST9={n_non_sc}: <0.2={counts['non_nom']['lt02']} ({100*counts['non_nom']['lt02']/n_non_sc:.1f}%), "
          f">=0.8={counts['non_nom']['ge08']} ({100*counts['non_nom']['ge08']/n_non_sc:.1f}%)")
    print(f"Fisher <0.2 (nom vs non-nom): OR={or_lt02:.4f}, two-sided P={p_lt02:.4f}")
    print(f"Fisher >=0.8 (nom vs non-nom): OR={or_ge08:.4f}, two-sided P={p_ge08:.4f}")
    print("Nominal CRC proteins scored in ST9:")
    for r in sorted([x for x in out_rows if x["nominal_p005"] and x["min_ST9_PepScore"]], key=lambda x: float(x["best_pval"])):
        print(f"  {r['protein']:10s} OR={float(r['best_OR']):.3f} P={float(r['best_pval']):.2e} Pep={float(r['min_ST9_PepScore']):.3f} PAV={r['ST9_PAV_rsids']} class={r['ST9_class']}")


def run_power_equivalence():
    mr = load_tsv(DATA / "eur_and_deconvolved_eas_mr.tsv")
    print("\n=== rs4926 PER-ALLELE POWER & EQUIVALENCE BOUNDS ===")
    targets = [r for r in mr if r.get("analysis") == "per_allele" and r.get("variant") == "rs4926"]
    assert targets, "No per_allele rs4926 rows found in eur_and_deconvolved_eas_mr.tsv"

    out_rows = []
    z_crit = stats.norm.ppf(0.975)
    for r in targets:
        name = r["outcome"]
        snp = r["variant"]
        b = float(r["b_out"])
        se = float(r["se_out"])
        pval = float(r["P"])
        or_est = math.exp(b)
        ci_lo = math.exp(b - z_crit * se)
        ci_hi = math.exp(b + z_crit * se)
        pws = {}
        for tor in (1.03, 1.05, 1.08, 1.115):
            ncp = math.log(tor) / se
            pws[tor] = 1.0 - stats.norm.cdf(z_crit - ncp) + stats.norm.cdf(-z_crit - ncp)
        md_or80 = math.exp((z_crit + stats.norm.ppf(0.80)) * se)
        out_rows.append({
            "cohort": name,
            "snp": snp,
            "beta": f"{b:.6f}",
            "se": f"{se:.6f}",
            "OR": f"{or_est:.4f}",
            "ci_lo": f"{ci_lo:.4f}",
            "ci_hi": f"{ci_hi:.4f}",
            "pval": f"{pval:.6e}",
            "power_OR1.03": f"{pws[1.03]:.4f}",
            "power_OR1.05": f"{pws[1.05]:.4f}",
            "power_OR1.08": f"{pws[1.08]:.4f}",
            "power_OR1.115": f"{pws[1.115]:.4f}",
            "min_detectable_OR_80pct": f"{md_or80:.4f}",
        })
        print(f"  {name:26s} b={b:+.4f} se={se:.4f} OR={or_est:.3f} ({ci_lo:.3f}-{ci_hi:.3f}) P={pval:.3e} | "
              f"Pwr[1.03={pws[1.03]:.1%}, 1.05={pws[1.05]:.1%}, 1.08={pws[1.08]:.1%}, 1.115={pws[1.115]:.1%}] | MDE80={md_or80:.3f}")

    out_path = DATA / "rs4926_power_equivalence.tsv"
    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    run_proteome_epitope_audit()
    run_power_equivalence()
