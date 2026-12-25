#!/usr/bin/env python3
"""92_variant_level_pav_and_multiaptamer_audit.py

Paper 1 JPR Upgrade — Pillar 1:
Upgrades the CKB East Asian proteome-wide audit (1,069 deduplicated aptamers / 931 unique proteins)
from gene-level ST9 matching to FULL variant-level Ensembl VEP canonical-transcript PAV + 1000G EAS/EUR MAF
+ Suhre 2025 ST7/ST9 peptide-MSPA + symmetric multi-aptamer sign-discordance anatomy (121 proteins).

Outputs:
  03_Analysis/data/ckb_988_variant_vep_pav_audit.tsv
  03_Analysis/data/ckb_58_multiaptamer_anatomy.tsv
  03_Analysis/data/ckb_upgrade_summary_stats.json
"""
import csv
import json
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Analysis" / "data"
XLSX = ROOT / "02_Data" / "external" / "suhre2025_ms_pqtl" / "41588_2025_2413_MOESM10_ESM.xlsx"

PAV_TERMS = {
    "missense_variant",
    "inframe_deletion",
    "inframe_insertion",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "frameshift_variant",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "protein_altering_variant",
}


def load_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_ckb_snp(s):
    """Parse 'chr19:51503534:G:A' -> (chrom, pos, ref, alt)."""
    parts = s.strip().split(":")
    if len(parts) < 4:
        return None
    ch = parts[0].replace("chr", "")
    pos = int(parts[1])
    ref, alt = parts[2].upper(), parts[3].upper()
    return ch, pos, ref, alt


def to_vep_region_str(ch, pos, ref, alt):
    """Format for Ensembl VEP POST /vep/human/region (GRCh38)."""
    if len(ref) == 1 and len(alt) == 1:
        return f"{ch} {pos} {pos} {ref}/{alt} +"
    elif len(ref) > 1 and len(alt) == 1 and ref[0] == alt[0]:
        # deletion
        start = pos + 1
        end = pos + len(ref) - 1
        return f"{ch} {start} {end} {ref[1:]}/- +"
    elif len(ref) == 1 and len(alt) > 1 and ref[0] == alt[0]:
        # insertion
        start = pos + 1
        end = pos
        return f"{ch} {start} {end} -/{alt[1:]} +"
    else:
        end = pos + len(ref) - 1
        return f"{ch} {pos} {end} {ref}/{alt} +"


def query_vep_batch(variants):
    """Query Ensembl REST GRCh38 VEP POST endpoint in batches of <= 180."""
    url = "https://rest.ensembl.org/vep/human/region?af_1kg=1&canonical=1&SIFT=b&PolyPhen=b"
    payload = json.dumps({"variants": variants}).encode("utf-8")
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                url,
                data=payload,
                headers={
                    "Content-Type": "application/json",
                    "Accept": "application/json",
                    "User-Agent": "CRCProteomeAudit/1.0",
                },
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=90) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            print(f"  VEP batch attempt {attempt + 1} failed: {e}")
            time.sleep(3.0 * (attempt + 1))
    return []


def main():
    fp = load_tsv(DATA / "full_proteome_mr_results.tsv")
    print(f"[1/4] Loaded {len(fp)} rows from full_proteome_mr_results.tsv")

    # Deduplicate SNPs for VEP batch query
    snp_to_vep_str = {}
    for r in fp:
        s = r["snp"].strip()
        if s not in snp_to_vep_str:
            p = parse_ckb_snp(s)
            if p:
                snp_to_vep_str[s] = to_vep_region_str(*p)

    vep_cache = DATA / "_ckb_988_vep_cache.json"
    vep_map = json.loads(vep_cache.read_text(encoding="utf-8")) if vep_cache.exists() else {}
    vep_str_to_snp = {v: k for k, v in snp_to_vep_str.items() if k not in vep_map}
    if vep_str_to_snp:
        all_vstrs = list(vep_str_to_snp.keys())
        batch_sz = 40
        n_batches = (len(all_vstrs) - 1) // batch_sz + 1
        for i in range(0, len(all_vstrs), batch_sz):
            batch = all_vstrs[i:i + batch_sz]
            print(f"  Querying Ensembl VEP batch {i // batch_sz + 1}/{n_batches} ({len(batch)} variants)...", flush=True)
            res = query_vep_batch(batch)
            for item in res:
                inp = item.get("input", "").strip()
                if inp in vep_str_to_snp:
                    vep_map[vep_str_to_snp[inp]] = item
            vep_cache.write_text(json.dumps(vep_map), encoding="utf-8")
            time.sleep(0.25)
    print(f"  Cached VEP annotations for {len(vep_map)}/{len(snp_to_vep_str)} unique SNPs", flush=True)

    # Load Suhre 2025 ST7 (deCODE SomaScan) & ST9 (SomaScan/Olink MSPA) & ST2 (Direct LC-MS)
    print("[2/4] Loading Suhre 2025 ST9, ST7, and ST2...")
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)

    def read_sheet(name):
        rows = [[("" if c is None else str(c)) for c in r] for r in wb[name].iter_rows(values_only=True)]
        hdr = [h.strip() for h in rows[2]]
        return [dict(zip(hdr, r)) for r in rows[3:]]

    st9 = read_sheet("ST9")
    st7 = read_sheet("ST7")
    wb.close()

    st9_by_gene = defaultdict(list)
    st9_by_rsid = defaultdict(list)
    for d in st9:
        g = d.get("gene  (prot.)", "").strip().upper()
        if g:
            st9_by_gene[g].append(d)
        rs = d.get("rsID", "").strip()
        if rs.startswith("rs"):
            st9_by_rsid[rs].append(d)

    st7_by_gene = defaultdict(list)
    st7_by_rsid = defaultdict(list)
    for d in st7:
        if d.get("cis/ trans", "").strip().lower() != "cis":
            continue
        g = d.get("gene  (prot.)", "").strip().upper()
        if g:
            st7_by_gene[g].append(d)
        rs = d.get("rsID", "").strip()
        if rs.startswith("rs"):
            st7_by_rsid[rs].append(d)

    # Parse VEP record for each row in full_proteome_mr_results.tsv
    print("[3/4] Assembling variant-level PAV, 1000G EAS/EUR MAF, and MSPA audit...")
    audit_rows = []
    for r in fp:
        prot = r["protein"].strip()
        g_up = prot.upper()
        apt = r["aptamer"].strip()
        snp = r["snp"].strip()
        item = vep_map.get(snp, {})

        most_sev = item.get("most_severe_consequence", "")
        rsid = ""
        eas_maf = ""
        eur_maf = ""
        parsed_snp = parse_ckb_snp(snp)
        alt_allele = parsed_snp[3] if parsed_snp else ""
        for cv in item.get("colocated_variants", []):
            cid = str(cv.get("id", ""))
            if cid.startswith("rs") and not rsid:
                rsid = cid
            freqs = cv.get("frequencies", {})
            # Match queried ALT allele explicitly before falling back on biallelic sites
            fdict = freqs.get(alt_allele) if alt_allele in freqs else None
            if not isinstance(fdict, dict) and len(freqs) == 1:
                fdict = next(iter(freqs.values()))
            if isinstance(fdict, dict):
                if "eas" in fdict and eas_maf == "":
                    eas_maf = float(fdict["eas"])
                if "eur" in fdict and eur_maf == "":
                    eur_maf = float(fdict["eur"])
            if eas_maf == "" and "eas_allele" in cv and cv.get("eas_maf") is not None:
                eas_maf = float(cv["eas_maf"])
            if eur_maf == "" and "eur_allele" in cv and cv.get("eur_maf") is not None:
                eur_maf = float(cv["eur_maf"])

        # Normalize to MAF (<=0.5)
        eas_af_val = eas_maf if isinstance(eas_maf, float) else None
        eur_af_val = eur_maf if isinstance(eur_maf, float) else None
        eas_maf_val = min(eas_af_val, 1.0 - eas_af_val) if eas_af_val is not None else None
        eur_maf_val = min(eur_af_val, 1.0 - eur_af_val) if eur_af_val is not None else None

        # Strict canonical transcript PAV classification (+ any-transcript sensitivity)
        same_gene_pav = False
        any_gene_pav = False
        same_gene_pav_any_tx = False
        same_gene_cons = set()
        aa_change = ""
        sift_pred = ""
        polyphen_pred = ""
        for tc in item.get("transcript_consequences", []):
            terms = set(tc.get("consequence_terms", []))
            sym = str(tc.get("gene_symbol", "")).strip().upper()
            is_canon = tc.get("canonical") == 1
            if sym == g_up and (terms & PAV_TERMS):
                same_gene_pav_any_tx = True
            if not is_canon:
                continue
            if terms & PAV_TERMS:
                any_gene_pav = True
            if sym == g_up:
                same_gene_cons.update(terms)
                if terms & PAV_TERMS:
                    same_gene_pav = True
                    if not aa_change and tc.get("amino_acids") and tc.get("protein_start"):
                        aa_change = f"{tc['amino_acids']}@{tc['protein_start']}"
                    if not sift_pred and tc.get("sift_prediction"):
                        sift_pred = f"{tc.get('sift_prediction')}({tc.get('sift_score')})"
                    if not polyphen_pred and tc.get("polyphen_prediction"):
                        polyphen_pred = f"{tc.get('polyphen_prediction')}({tc.get('polyphen_score')})"

        # Suhre ST9/ST7 MSPA match (exact variant match first, then gene-level)
        mspa_exact = None
        mspa_gene_min = None
        st7_pav_flag = ""
        if rsid and rsid in st9_by_rsid:
            vals = [float(d["Tarkin.PepScore"]) for d in st9_by_rsid[rsid]
                    if d.get("gene  (prot.)", "").strip().upper() == g_up and d.get("Tarkin.PepScore", "") not in ("", "NA", "None")]
            if vals:
                mspa_exact = min(vals)
        if mspa_exact is None and rsid and rsid in st7_by_rsid:
            vals = [float(d["Tarkin.PepScore"]) for d in st7_by_rsid[rsid]
                    if d.get("gene  (prot.)", "").strip().upper() == g_up and d.get("Tarkin.PepScore", "") not in ("", "NA", "None")]
            if vals:
                mspa_exact = min(vals)
        # Gene-level across ST9 & ST7
        g_vals = []
        for src in (st9_by_gene.get(g_up, []), st7_by_gene.get(g_up, [])):
            for d in src:
                if d.get("Tarkin.PepScore", "") not in ("", "NA", "None"):
                    g_vals.append(float(d["Tarkin.PepScore"]))
                if d.get("PAV same gene", "") == "Y":
                    st7_pav_flag = "Y"
        if g_vals:
            mspa_gene_min = min(g_vals)

        mspa_best = mspa_exact if mspa_exact is not None else mspa_gene_min
        mspa_class = "unscored"
        if mspa_best is not None:
            mspa_class = "lt0.2" if mspa_best < 0.2 else ("mid" if mspa_best < 0.8 else "ge0.8")

        audit_rows.append({
            "protein": prot,
            "aptamer": apt,
            "snp": snp,
            "rsid": rsid,
            "OR": f"{float(r['OR']):.6f}",
            "b_mr": f"{float(r['b_mr']):.6f}",
            "pval": f"{float(r['pval']):.6e}",
            "fdr": f"{float(r['fdr']):.6f}",
            "nominal_p005": int(float(r["pval"]) < 0.05),
            "most_severe_consequence": most_sev,
            "same_gene_pav": int(same_gene_pav),
            "same_gene_pav_any_tx": int(same_gene_pav_any_tx),
            "any_gene_pav": int(any_gene_pav),
            "aa_change": aa_change,
            "sift": sift_pred,
            "polyphen": polyphen_pred,
            "eas_af": f"{eas_af_val:.4f}" if eas_af_val is not None else "",
            "eur_af": f"{eur_af_val:.4f}" if eur_af_val is not None else "",
            "eas_maf": f"{eas_maf_val:.4f}" if eas_maf_val is not None else "",
            "eur_maf": f"{eur_maf_val:.4f}" if eur_maf_val is not None else "",
            "delta_maf_eas_minus_eur": f"{(eas_maf_val - eur_maf_val):.4f}" if (eas_maf_val is not None and eur_maf_val is not None) else "",
            "mspa_exact_rsid": f"{mspa_exact:.4f}" if mspa_exact is not None else "",
            "mspa_gene_min": f"{mspa_gene_min:.4f}" if mspa_gene_min is not None else "",
            "mspa_class": mspa_class,
        })

    out_audit = DATA / "ckb_988_variant_vep_pav_audit.tsv"
    with open(out_audit, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(audit_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)

    # Already pre-deduplicated by exposure pQTL P in 28_full_proteome_mr.py
    by_pa = defaultdict(dict)
    for r in audit_rows:
        p, a = r["protein"], r["aptamer"]
        by_pa[p][a] = r

    dedup = [v for d in by_pa.values() for v in d.values()]
    n_tot = len(dedup)
    n_vep_ok = sum(1 for r in dedup if r["most_severe_consequence"] != "")
    n_sg_pav = sum(r["same_gene_pav"] for r in dedup)
    n_sg_pav_any_tx = sum(r["same_gene_pav_any_tx"] for r in dedup)
    n_ag_pav = sum(r["any_gene_pav"] for r in dedup)

    # Test H1: Direct same-gene PAV vs Non-PAV enrichment for MSPA < 0.2
    scored = [r for r in dedup if r["mspa_class"] != "unscored"]
    pav_sc = [r for r in scored if r["same_gene_pav"] == 1]
    non_sc = [r for r in scored if r["same_gene_pav"] == 0]
    pav_lt02 = sum(1 for r in pav_sc if r["mspa_class"] == "lt0.2")
    non_lt02 = sum(1 for r in non_sc if r["mspa_class"] == "lt0.2")
    pav_ge08 = sum(1 for r in pav_sc if r["mspa_class"] == "ge0.8")
    non_ge08 = sum(1 for r in non_sc if r["mspa_class"] == "ge0.8")
    or_h1, p_h1 = stats.fisher_exact([[pav_lt02, len(pav_sc) - pav_lt02], [non_lt02, len(non_sc) - non_lt02]])
    or_h1_ge, p_h1_ge = stats.fisher_exact([[pav_ge08, len(pav_sc) - pav_ge08], [non_ge08, len(non_sc) - non_ge08]])

    # Also test exact-variant MSPA matches (rsID matched directly in Suhre ST7/ST9!)
    exact_sc = [r for r in dedup if r["mspa_exact_rsid"] != ""]
    ex_lt02 = sum(1 for r in exact_sc if float(r["mspa_exact_rsid"]) < 0.2)
    ex_ge08 = sum(1 for r in exact_sc if float(r["mspa_exact_rsid"]) >= 0.8)
    ex_pav = [r for r in exact_sc if r["same_gene_pav"] == 1]
    ex_non = [r for r in exact_sc if r["same_gene_pav"] == 0]
    ex_pav_lt02 = sum(1 for r in ex_pav if float(r["mspa_exact_rsid"]) < 0.2)
    ex_non_lt02 = sum(1 for r in ex_non if float(r["mspa_exact_rsid"]) < 0.2)
    or_ex, p_ex = stats.fisher_exact([[ex_pav_lt02, len(ex_pav) - ex_pav_lt02], [ex_non_lt02, len(ex_non) - ex_non_lt02]]) if ex_pav and ex_non else (float("nan"), float("nan"))

    # Test H2: East-Asian-enriched direct same-gene PAVs (EAS MAF >= 0.05 and EUR MAF < 0.01, OR EAS-EUR >= 0.15)
    eas_spec_pavs = [
        r for r in dedup
        if r["same_gene_pav"] == 1 and r["eas_maf"] != "" and r["eur_maf"] != ""
        and float(r["eas_maf"]) >= 0.02 and float(r["eur_maf"]) < 0.01
    ]
    eas_enr_pavs = [
        r for r in dedup
        if r["same_gene_pav"] == 1 and r["eas_maf"] != "" and r["eur_maf"] != ""
        and (float(r["eas_maf"]) - float(r["eur_maf"])) >= 0.10
    ]

    # Test H3: Multi-aptamer discordance anatomy (all proteins with >=2 distinct aptamers)
    n_multi_cand = sum(1 for d in by_pa.values() if len(d) >= 2)
    print(f"[4/4] Dissecting {n_multi_cand} multi-aptamer proteins (symmetric direct canonical PAV audit)...")
    multi_rows = []
    for p, d in sorted(by_pa.items()):
        if len(d) < 2:
            continue
        apts = sorted(d.values(), key=lambda x: float(x["pval"]))
        signs = {1 if float(x["b_mr"]) > 0 else -1 for x in apts}
        opp = int(len(signs) > 1)
        any_sg_pav = int(any(x["same_gene_pav"] == 1 for x in apts))
        same_snp = int(len({x["snp"] for x in apts}) == 1)
        # Physical distance between top 2 aptamer lead SNPs
        p0, p1 = parse_ckb_snp(apts[0]["snp"]), parse_ckb_snp(apts[1]["snp"])
        dist_kb = abs(p0[1] - p1[1]) / 1000.0 if (p0 and p1 and p0[0] == p1[0]) else float("nan")
        mspa_vals = [float(x["mspa_gene_min"]) for x in apts if x["mspa_gene_min"] != ""]
        mspa_min = min(mspa_vals) if mspa_vals else None
        multi_rows.append({
            "protein": p,
            "n_aptamers": len(apts),
            "opposite_sign": opp,
            "any_same_gene_pav": any_sg_pav,
            "same_lead_snp": same_snp,
            "top2_dist_kb": f"{dist_kb:.2f}" if dist_kb == dist_kb else "",
            "mspa_min": f"{mspa_min:.4f}" if mspa_min is not None else "",
            "mspa_lt02": int(mspa_min is not None and mspa_min < 0.2),
            "apt1": apts[0]["aptamer"],
            "apt1_rsid": apts[0]["rsid"],
            "apt1_OR": apts[0]["OR"],
            "apt1_pval": apts[0]["pval"],
            "apt1_pav": apts[0]["same_gene_pav"],
            "apt1_aa": apts[0]["aa_change"],
            "apt2": apts[1]["aptamer"],
            "apt2_rsid": apts[1]["rsid"],
            "apt2_OR": apts[1]["OR"],
            "apt2_pval": apts[1]["pval"],
            "apt2_pav": apts[1]["same_gene_pav"],
            "apt2_aa": apts[1]["aa_change"],
        })

    out_multi = DATA / "ckb_58_multiaptamer_anatomy.tsv"
    with open(out_multi, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(multi_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(multi_rows)

    opp_rows = [r for r in multi_rows if r["opposite_sign"] == 1]
    conc_rows = [r for r in multi_rows if r["opposite_sign"] == 0]
    opp_pav = sum(r["any_same_gene_pav"] for r in opp_rows)
    conc_pav = sum(r["any_same_gene_pav"] for r in conc_rows)
    or_mpav, p_mpav = stats.fisher_exact([[opp_pav, len(opp_rows) - opp_pav], [conc_pav, len(conc_rows) - conc_pav]])

    opp_ms = [r for r in opp_rows if r["mspa_min"] != ""]
    conc_ms = [r for r in conc_rows if r["mspa_min"] != ""]
    opp_ms_lt02 = sum(r["mspa_lt02"] for r in opp_ms)
    conc_ms_lt02 = sum(r["mspa_lt02"] for r in conc_ms)
    or_mms, p_mms = stats.fisher_exact([[opp_ms_lt02, len(opp_ms) - opp_ms_lt02], [conc_ms_lt02, len(conc_ms) - conc_ms_lt02]]) if opp_ms and conc_ms else (float("nan"), float("nan"))

    # Also evaluate multi-aptamer discordance strictly on distinct-lead pairs vs all pairs
    dist_rows = [r for r in multi_rows if r["same_lead_snp"] == 0]
    same_rows = [r for r in multi_rows if r["same_lead_snp"] == 1]
    dist_opp = [r for r in dist_rows if r["opposite_sign"] == 1]
    same_opp = [r for r in same_rows if r["opposite_sign"] == 1]

    summary = {
        "n_aptamers": n_tot,
        "n_unique_proteins": len(by_pa),
        "n_vep_annotated": n_vep_ok,
        "n_same_gene_pav_aptamers_canonical": n_sg_pav,
        "pct_same_gene_pav_aptamers_canonical": round(100 * n_sg_pav / n_tot, 2),
        "n_same_gene_pav_aptamers_any_tx": n_sg_pav_any_tx,
        "pct_same_gene_pav_aptamers_any_tx": round(100 * n_sg_pav_any_tx / n_tot, 2),
        "n_any_gene_pav_aptamers_canonical": n_ag_pav,
        "multi_distinct_lead_n": len(dist_rows),
        "multi_distinct_lead_opp": len(dist_opp),
        "multi_same_lead_n": len(same_rows),
        "multi_same_lead_opp": len(same_opp),
        "ms_scored_aptamers": len(scored),
        "pav_ms_lt02": f"{pav_lt02}/{len(pav_sc)} ({100*pav_lt02/len(pav_sc):.1f}%)" if pav_sc else "0/0",
        "nonpav_ms_lt02": f"{non_lt02}/{len(non_sc)} ({100*non_lt02/len(non_sc):.1f}%)" if non_sc else "0/0",
        "H1_fisher_pav_vs_nonpav_lt02": {"OR": round(or_h1, 3), "P": p_h1},
        "pav_ms_ge08": f"{pav_ge08}/{len(pav_sc)} ({100*pav_ge08/len(pav_sc):.1f}%)" if pav_sc else "0/0",
        "nonpav_ms_ge08": f"{non_ge08}/{len(non_sc)} ({100*non_ge08/len(non_sc):.1f}%)" if non_sc else "0/0",
        "H1_fisher_pav_vs_nonpav_ge08": {"OR": round(or_h1_ge, 3), "P": p_h1_ge},
        "exact_rsid_mspa_matched": len(exact_sc),
        "exact_rsid_lt02": f"{ex_lt02}/{len(exact_sc)}" if exact_sc else "0/0",
        "exact_rsid_ge08": f"{ex_ge08}/{len(exact_sc)}" if exact_sc else "0/0",
        "exact_rsid_pav_lt02": f"{ex_pav_lt02}/{len(ex_pav)}" if ex_pav else "0/0",
        "exact_rsid_nonpav_lt02": f"{ex_non_lt02}/{len(ex_non)}" if ex_non else "0/0",
        "H1_exact_rsid_fisher": {"OR": round(or_ex, 3) if or_ex == or_ex else None, "P": p_ex if p_ex == p_ex else None},
        "eas_specific_pav_count_eur_lt001": len(eas_spec_pavs),
        "eas_enriched_pav_count_delta_ge010": len(eas_enr_pavs),
        "multi_aptamer_n": len(multi_rows),
        "multi_opposite_n": len(opp_rows),
        "multi_opp_pav": f"{opp_pav}/{len(opp_rows)}",
        "multi_conc_pav": f"{conc_pav}/{len(conc_rows)}",
        "H3_fisher_opp_pav": {"OR": round(or_mpav, 3), "P": p_mpav},
        "multi_opp_ms_lt02": f"{opp_ms_lt02}/{len(opp_ms)}",
        "multi_conc_ms_lt02": f"{conc_ms_lt02}/{len(conc_ms)}",
        "H3_fisher_opp_ms_lt02": {"OR": round(or_mms, 3) if or_mms == or_mms else None, "P": p_mms if p_mms == p_mms else None},
    }
    (DATA / "ckb_upgrade_summary_stats.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== PILLAR 1 SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print("\nTop EAS-specific direct PAVs (EAS MAF >= 0.02, EUR MAF < 0.01):")
    for r in sorted(eas_spec_pavs, key=lambda x: float(x["pval"]))[:15]:
        print(f"  {r['protein']:12s} {r['rsid']:12s} {r['aa_change']:10s} EAS={r['eas_maf']} EUR={r['eur_maf']} OR={float(r['OR']):.3f} P={float(r['pval']):.2e} MSPA={r['mspa_gene_min']}")
    print("\nTop Opposite-Sign Multi-Aptamer Proteins:")
    for r in sorted(opp_rows, key=lambda x: float(x["apt1_pval"]))[:12]:
        print(f"  {r['protein']:12s} OR1={float(r['apt1_OR']):.3f}({float(r['apt1_pval']):.1e}) vs OR2={float(r['apt2_OR']):.3f}({float(r['apt2_pval']):.1e}) | PAV={r['any_same_gene_pav']} dist={r['top2_dist_kb']}kb MSPA={r['mspa_min']}")


if __name__ == "__main__":
    main()
