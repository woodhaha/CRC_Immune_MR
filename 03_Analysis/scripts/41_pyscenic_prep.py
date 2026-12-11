#!/usr/bin/env python3
"""pySCENIC 输入准备：GSE178341(已下采样20k) 表达矩阵(genes×cells) + 正确 TF 列表(gene_name 列)。"""
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc

H5AD = "03_Analysis/data/gse178341_celloracle.h5ad"
MOTIF_TBL = "02_Data/cisTarget/motifs-v9-nr.hgnc-m0.001-o0.0.tbl"
OUT_MATRIX = "03_Analysis/data/pyscenic_expr.csv"
OUT_TF = "03_Analysis/data/pyscenic_tf.txt"

adata = ad.read_h5ad(H5AD)
print("h5ad:", adata.shape)

# X 是 raw counts（18_celloracle_prep.py 显式恢复 raw counts 到 .X）；normalize/log1p 由 CellOracle 内部处理
# HVG（用现成 highly_variable 若可用，否则重算）
if "highly_variable" not in adata.var or adata.var["highly_variable"].sum() == 0:
    sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3" if False else "seurat")
hvg = set(adata.var_names[adata.var["highly_variable"]])

# TF 列表：motif 表的 gene_name 列（第 6 列，0-indexed=5）
motif = pd.read_csv(MOTIF_TBL, sep="\t", comment="#", header=None, usecols=[5])
tf_names = sorted(set(motif.iloc[:, 0].dropna().astype(str)))
print("TF count (gene_name):", len(tf_names))

genes_avail = set(adata.var_names)
tf_avail = [g for g in tf_names if g in genes_avail]
keep = sorted(hvg | set(tf_avail) | {"SERPING1"})
keep = [g for g in keep if g in genes_avail]
print("final genes:", len(keep), "| SERPING1 in:", "SERPING1" in keep, "| STAT1 in:", "STAT1" in keep, "| STAT3 in:", "STAT3" in keep)

X = adata[:, keep].X
X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
expr = pd.DataFrame(X.T, index=keep, columns=adata.obs_names)
expr.to_csv(OUT_MATRIX)
with open(OUT_TF, "w") as fh:
    fh.write("\n".join(tf_avail))
print("saved", OUT_MATRIX, OUT_TF, "| n TFs:", len(tf_avail))
