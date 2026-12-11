#!/usr/bin/env python3
"""R1 m6: 从当前 TSV 再生 TableS1_full_mr_results.tsv（旧版是一阶 SE，与正文 full delta 不符）。"""
import csv
from pathlib import Path
ROOT = Path(r"F:\Researching\CRC_Immune_MR")
DATA = ROOT / "03_Analysis/data"
rows = []
for fn, layer in (("mr_results.tsv", "pQTL"), ("eqtl_mr_results.tsv", "eQTL")):
    for r in csv.DictReader(open(DATA / fn, encoding="utf-8"), delimiter="\t"):
        rows.append({"layer": layer, "gene": r["gene"], "outcome": r["outcome"],
                     "snp": r.get("snp", r.get("SNP", "")), "OR": r["OR"],
                     "beta_mr": r["beta_mr"], "se_mr": r["se_mr"], "pval": r["pval"], "fdr": r["fdr"]})
out = DATA / "TableS1_full_mr_results.tsv"
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(f"wrote {out} ({len(rows)} rows, full delta-method SE)")