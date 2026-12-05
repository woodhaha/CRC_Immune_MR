#!/usr/bin/env python3
"""GSE178341: 提取基因面板每细胞表达（向量化，逐基因 np.where）
输出：03_Analysis/data/gse178341_panel.tsv
"""
import h5py, numpy as np

PANEL = ["SERPING1", "C1QA", "C1QB", "C1QC", "C3", "C1R", "C1S", "CFH",
         "MRC1", "CD163", "NOS2", "IL1B", "TNF", "CD68", "ITGAX",
         "CD274", "PDCD1", "CTLA4", "CD86", "HLA-DRA"]

f = h5py.File("02_Data/GEO/GSE178341_crc10x_full.h5", "r")
names = f["matrix/features/name"][:]
names = [n.decode() if isinstance(n, bytes) else n for n in names]
name2idx = {n: i for i, n in enumerate(names)}

indices = f["matrix/indices"][:]
data = f["matrix/data"][:]
indptr = f["matrix/indptr"][:]
barcodes = f["matrix/barcodes"][:]
barcodes = [b.decode() if isinstance(b, bytes) else b for b in barcodes]
f.close()

# SERPING1 表达的细胞（髓系/基质为主）
serp_idx = name2idx["SERPING1"]
pos = np.where(indices == serp_idx)[0]
serp_cells = np.unique(np.searchsorted(indptr, pos, side="right") - 1)
print(f"SERPING1 表达细胞: {len(serp_cells)}")
cell_map = {c: i for i, c in enumerate(serp_cells)}

# 逐基因向量化提取
result = {g: np.zeros(len(serp_cells)) for g in PANEL}
for g in PANEL:
    gi = name2idx[g]
    p = np.where(indices == gi)[0]
    cells = np.searchsorted(indptr, p, side="right") - 1
    for c, v in zip(cells, data[p]):
        if c in cell_map:
            result[g][cell_map[c]] = v

with open("03_Analysis/data/gse178341_panel.tsv", "w") as o:
    o.write("cellID\t" + "\t".join(PANEL) + "\n")
    for c in serp_cells:
        row = [barcodes[c]] + [f"{result[g][cell_map[c]]:.2f}" for g in PANEL]
        o.write("\t".join(row) + "\n")
print("写出: gse178341_panel.tsv")
