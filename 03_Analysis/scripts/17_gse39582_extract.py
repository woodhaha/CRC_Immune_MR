#!/usr/bin/env python3
"""GSE39582: extract SERPING1 (200986_at) + MMR status -> data/gse39582_serping1.tsv"""
import gzip

fn = "02_Data/GEO/GSE39582_series_matrix.txt.gz"
samples, mmr = [], []
with gzip.open(fn, "rt") as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("!Sample_characteristics_ch1") and "mmr.status" in line:
            mmr = [c.split("mmr.status: ")[-1].strip('"') for c in line.split("\t")[1:]]
        elif line.startswith("!Sample_geo_accession"):
            samples = [s.strip('"') for s in line.split("\t")[1:]]
        elif line.startswith("!series_matrix_table_begin"):
            f.readline()  # ID_REF header
            break
    out = open("03_Analysis/data/gse39582_serping1.tsv", "w")
    out.write("sample\tmmr\tSERPING1\n")
    for line in f:
        p = [c.strip('"') for c in line.rstrip("\n").split("\t")]
        if p[0] == "200986_at":
            for s, m, v in zip(samples, mmr, p[1:]):
                out.write(f"{s}\t{m}\t{v}\n")
            break
    out.close()

import csv
from collections import Counter
rows = list(csv.DictReader(open("03_Analysis/data/gse39582_serping1.tsv"), delimiter="\t"))
print("total", len(rows), "mmr", Counter(r["mmr"] for r in rows))
for m in ("dMMR", "pMMR"):
    vs = [float(r["SERPING1"]) for r in rows if r["mmr"] == m]
    print(f"{m} n={len(vs)} mean={sum(vs)/len(vs):.2f}")
