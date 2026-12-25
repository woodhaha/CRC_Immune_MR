#!/usr/bin/env python3
"""Proteome-wide cis-pQTL -> BBJ CRC Wald-ratio MR (CKB ST3 non-MHC).
Exposure: CKB ST3 cis-pQTLs (GRCh38, effect allele=EA), pre-deduplicated to one
          lead variant per (protein, aptamer) by lowest exposure pQTL P-value.
Outcome : BBJ CRC (GRCh37/hg19, effect allele=Allele2).
Pipeline: Read ST3 cis -> exclude GRCh38 extended MHC (chr6:25.5-34.0 Mb) ->
          deduplicate per (protein, aptamer) by exposure P -> 0-based BED
          liftover hg38->hg19 -> defaultdict(list) multi-aptamer BBJ match ->
          biallelic {EA, REF} alignment -> full delta-method Wald MR -> BH-FDR.
Output  : 03_Analysis/data/full_proteome_mr_results.tsv
"""
import csv
import gzip
import json
import zipfile
from collections import defaultdict
from math import exp, sqrt
from pathlib import Path

import openpyxl
from pyliftover import LiftOver
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "02_Data" / "GWAS"
CHAIN = BASE / "hg38ToHg19.over.chain.gz"
XLSX = ROOT / "02_Data" / "pQTL" / "CKB_pQTL_supplementary_tables.xlsx"
ZIP = BASE / "hum0197.v3.BBJ.CC.v1.zip"
INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
OUT = ROOT / "03_Analysis" / "data" / "full_proteome_mr_results.tsv"
SUMMARY_OUT = ROOT / "03_Analysis" / "data" / "full_proteome_mr_summary.json"

lo = LiftOver(str(CHAIN))


def bh_fdr(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    fdr = [1.0] * n
    for rank, i in enumerate(order, 1):
        fdr[i] = min(pvals[i] * n / rank, 1.0)
    for i in range(n - 2, -1, -1):
        fdr[order[i]] = min(fdr[order[i]], fdr[order[i + 1]])
    return fdr


def wald(EA, REF, b_exp, se_exp, o):
    # Verify biallelic match {EA, REF} == {Allele2, Allele1}
    if o["EA"] == EA and o["OA"] == REF:
        b_out = o["beta"]
    elif o["EA"] == REF and o["OA"] == EA:
        b_out = -o["beta"]
    else:
        return None
    b_mr = b_out / b_exp
    se_mr = abs(o["se"] / b_exp) if b_out == 0 else abs(b_mr) * sqrt((o["se"] / b_out) ** 2 + (se_exp / b_exp) ** 2)
    p = 2 * (1 - stats.norm.cdf(abs(b_mr / se_mr))) if se_mr > 0 else 1.0
    return b_mr, se_mr, p


def main():
    print("Reading CKB ST3 cis-pQTLs...")
    inst = []
    wb = openpyxl.load_workbook(XLSX, read_only=True)
    ws = wb["ST3"]
    rows = ws.iter_rows(values_only=True)
    next(rows)
    hdr = next(rows)
    assert hdr[0] == "Aptamer", hdr
    for r in rows:
        if r[2] == "cis" and r[3] and r[4] and r[8] and r[12] is not None:
            inst.append({
                "aptamer": str(r[0]).strip(),
                "protein": str(r[1]).strip(),
                "snp": str(r[3]).strip(),
                "chr": int(r[4]),
                "bp": int(r[5]),
                "EA": str(r[8]).strip().upper(),
                "REF": str(r[9]).strip().upper(),
                "eaf": float(r[10]) if r[10] is not None else None,
                "BETA": float(r[12]),
                "SE": float(r[13]),
                "P": float(r[14]),
            })
    wb.close()
    print(f"Total ST3 cis rows: {len(inst)}")

    # Exclude extended MHC (GRCh38 chr6:25.5-34.0 Mb)
    non_mhc_raw = [r for r in inst if not (r["chr"] == 6 and 25500000 <= r["bp"] <= 34000000)]
    mhc_n = len(inst) - len(non_mhc_raw)

    # Deduplicate to one pre-specified lead SNP per (protein, aptamer) by lowest exposure pQTL P
    by_pa = defaultdict(list)
    for r in non_mhc_raw:
        by_pa[(r["protein"], r["aptamer"])].append(r)
    non_mhc = [min(v, key=lambda x: (x["P"], -abs(x["BETA"] / max(x["SE"], 1e-12)))) for v in by_pa.values()]
    print(f"MHC excluded: {mhc_n} | non-MHC raw rows: {len(non_mhc_raw)} -> deduplicated aptamers (by exposure P): {len(non_mhc)}")

    # 0-based BED liftover hg38 -> hg19 (input bp-1, output +1)
    ok_lo = []
    for r in non_mhc:
        res = lo.convert_coordinate("chr" + str(r["chr"]), r["bp"] - 1)
        if res:
            c19_str = res[0][0].replace("chr", "")
            if c19_str.isdigit():
                r["c19"], r["p19"] = int(c19_str), int(res[0][1]) + 1
                ok_lo.append(r)
    print(f"Liftover hg38->hg19 succeeded: {len(ok_lo)}/{len(non_mhc)}")

    # Use defaultdict(list) so shared-SNP multi-aptamer pairs NEVER overwrite each other!
    keys = defaultdict(list)
    for r in ok_lo:
        keys[(r["c19"], r["p19"])].append(r)
    shared_sites = sum(1 for v in keys.values() if len(v) > 1)
    shared_rows = sum(len(v) - 1 for v in keys.values() if len(v) > 1)
    print(f"Unique hg19 sites: {len(keys)} | sites shared by >=2 aptamers: {shared_sites} (+{shared_rows} previously overwritten rows recovered)")

    # Stream BBJ CRC GWAS and retain ALL allelic entries at each matched (chr, pos)
    out_by_pos = defaultdict(list)
    with zipfile.ZipFile(ZIP) as z, gzip.open(z.open(INNER), "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            try:
                c = int(float(p[idx["CHR"]]))
                pos = int(float(p[idx["POS"]]))
            except (ValueError, IndexError):
                continue
            if (c, pos) in keys:
                out_by_pos[(c, pos)].append({
                    "snp": p[idx["SNPID"]],
                    "EA": p[idx["Allele2"]].upper(),
                    "OA": p[idx["Allele1"]].upper(),
                    "beta": float(p[idx["BETA"]]),
                    "se": float(p[idx["SE"]]),
                    "p": float(p[idx["p.value"]]),
                })

    results = []
    for r in ok_lo:
        cands = out_by_pos.get((r["c19"], r["p19"]), [])
        matched = None
        for o in cands:
            w = wald(r["EA"], r["REF"], r["BETA"], r["SE"], o)
            if w is not None:
                matched = w
                break
        if matched is None:
            continue
        b_mr, se_mr, p = matched
        results.append({
            "protein": r["protein"],
            "aptamer": r["aptamer"],
            "snp": r["snp"],
            "exp_p": f"{r['P']:.3e}",
            "b_mr": b_mr,
            "se_mr": se_mr,
            "pval": p,
            "OR": exp(b_mr),
        })

    fdrs = bh_fdr([r["pval"] for r in results])
    for r, f in zip(results, fdrs):
        r["fdr"] = f

    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, delimiter="\t", fieldnames=["protein", "aptamer", "snp", "exp_p", "b_mr", "se_mr", "pval", "OR", "fdr"])
        w.writeheader()
        w.writerows(results)

    # Sensitivity: one aptamer per protein (lowest exposure pQTL P)
    by_prot = defaultdict(list)
    for r in results:
        by_prot[r["protein"]].append(r)
    one_per_prot = [min(v, key=lambda x: float(x["exp_p"])) for v in by_prot.values()]
    opp_fdrs = bh_fdr([r["pval"] for r in one_per_prot])
    for r, f in zip(one_per_prot, opp_fdrs):
        r["fdr_1per_prot"] = f

    serp_rows = [r for r in results if r["protein"] == "SERPING1"]
    serp_1pp = [r for r in one_per_prot if r["protein"] == "SERPING1"]
    multi_prots = {k: v for k, v in by_prot.items() if len(v) >= 2}
    opp_multi = [k for k, v in multi_prots.items() if len({1 if x["b_mr"] > 0 else -1 for x in v}) > 1]

    summary = {
        "st3_cis_rows": len(inst),
        "mhc_excluded": mhc_n,
        "non_mhc_dedup_aptamers": len(non_mhc),
        "liftover_ok": len(ok_lo),
        "shared_pos_recovered_rows": shared_rows,
        "valid_bbj_matched_aptamers": len(results),
        "valid_unique_proteins": len(by_prot),
        "nominal_p005_aptamers": sum(1 for r in results if r["pval"] < 0.05),
        "nominal_p005_unique_proteins": sum(1 for k, v in by_prot.items() if any(x["pval"] < 0.05 for x in v)),
        "fdr_lt005_aptamers": sum(1 for r in results if r["fdr"] < 0.05),
        "multi_aptamer_proteins": len(multi_prots),
        "multi_aptamer_opposite_sign": len(opp_multi),
        "multi_aptamer_opposite_pct": round(100.0 * len(opp_multi) / max(len(multi_prots), 1), 2),
        "top5_aptamers": sorted(results, key=lambda x: x["pval"])[:5],
        "serping1_aptamers": serp_rows,
        "serping1_1per_prot": serp_1pp,
    }
    SUMMARY_OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== FIXED 28_full_proteome_mr SUMMARY ===")
    print(json.dumps({k: v for k, v in summary.items() if k != "top5_aptamers"}, indent=2))
    print("Top 5 aptamers:")
    for r in summary["top5_aptamers"]:
        print(f"  {r['protein']:10s} {r['aptamer']:14s} OR={r['OR']:.3f} P={r['pval']:.2e} FDR={r['fdr']:.4f}")


if __name__ == "__main__":
    main()
