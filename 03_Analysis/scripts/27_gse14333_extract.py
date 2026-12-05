#!/usr/bin/env python3
"""GSE14333 (Jorissen 2009): extract SERPING1 (200986_at) + Location/Dukes/DFS -> data/gse14333_serping1.tsv"""
import gzip, csv
from collections import Counter

fn = "02_Data/GEO/GSE14333_series_matrix.txt.gz"
chars, samples = [], []
with gzip.open(fn, "rt") as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("!Sample_characteristics_ch1"):
            chars = line.split("\t")[1:]
        elif line.startswith("!Sample_geo_accession"):
            samples = [s.strip('"') for s in line.split("\t")[1:]]
        elif line.startswith("!series_matrix_table_begin"):
            f.readline()
            break
    serping1 = None
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[0].strip('"') == "200986_at":
            serping1 = [v.strip('"') for v in p[1:]]
            break


def parse(c):
    d = {}
    for kv in c.strip('"').split("; "):
        if ": " in kv:
            k, v = kv.split(": ", 1)
            d[k.strip()] = v.strip()
    return d


rows = []
for s, c, v in zip(samples, chars, serping1):
    d = parse(c)
    rows.append((s, d.get("Location", ""), d.get("DukesStage", ""),
                 d.get("DFS_Time", ""), d.get("DFS_Cens", ""), v))

with open("03_Analysis/data/gse14333_serping1.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["sample", "location", "dukes", "dfs_time", "dfs_cens", "SERPING1"])
    w.writerows(rows)

print("总样本:", len(rows))
print("Location:", dict(Counter(r[1] for r in rows)))
print("DukesStage:", dict(Counter(r[2] for r in rows)))
print("DFS_Cens 分布:", dict(Counter(r[4] for r in rows)))
has_dfs = [r for r in rows if r[3] not in ("", "NA", "N/A")]
print("有 DFS_Time 的样本:", len(has_dfs))
