#!/usr/bin/env python3
"""GSE178341 scRNA: 提取 SERPING1 每细胞表达（10x 稀疏矩阵，370k 细胞）
输出：03_Analysis/data/gse178341_serping1_cells.tsv
"""
import h5py, numpy as np

f = h5py.File("02_Data/GEO/GSE178341_crc10x_full.h5", "r")
names = f["matrix/features/name"][:]
names = [n.decode() if isinstance(n, bytes) else n for n in names]
serp_idx = names.index("SERPING1")
print("SERPING1 索引:", serp_idx)

# 载入（9GB，内存够）
indices = f["matrix/indices"][:]
data = f["matrix/data"][:]
indptr = f["matrix/indptr"][:]
barcodes = f["matrix/barcodes"][:]
barcodes = [b.decode() if isinstance(b, bytes) else b for b in barcodes]
f.close()

pos = np.where(indices == serp_idx)[0]
serp_values = data[pos]
cell_of = np.searchsorted(indptr, pos, side="right") - 1
print(f"SERPING1 表达细胞数: {len(pos)} / {len(barcodes)}")
print(f"SERPING1 值范围: {serp_values.min():.1f} - {serp_values.max():.1f}")

# 存盘
with open("03_Analysis/data/gse178341_serping1_cells.tsv", "w") as o:
    o.write("cellID\tSERPING1\n")
    for c, v in zip(cell_of, serp_values):
        o.write(f"{barcodes[c]}\t{v:.4f}\n")
print("写出: gse178341_serping1_cells.tsv")
