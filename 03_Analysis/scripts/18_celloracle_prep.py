#!/usr/bin/env python3
"""CellOracle prep: load GSE178341 10x -> AnnData (raw count), subsample,
annotate clusters, compute PCA/neighbors, save h5ad for GRN inference.

Runs in the .celloracle_env (scanpy/anndata present after celloracle install).
"""
import sys, gzip
import numpy as np
import h5py
import scanpy as sc

H5 = "02_Data/GEO/GSE178341_crc10x_full.h5"
CLUSTER = "02_Data/GEO/GSE178341_cluster.csv.gz"
OUT = "03_Analysis/data/gse178341_celloracle.h5ad"
N_CELLS = 20000  # CellOracle recommends <=30k

# 1) load 10x matrix (CSC) -> AnnData raw count
f = h5py.File(H5, "r")
names = [n.decode() if isinstance(n, bytes) else n for n in f["matrix/features/name"][:]]
barcodes = [b.decode() if isinstance(b, bytes) else b for b in f["matrix/barcodes"][:]]
import scipy.sparse as sp
X = sp.csc_matrix((f["matrix/data"][:], f["matrix/indices"][:], f["matrix/indptr"][:]),
                  shape=(len(names), len(barcodes))).T.tocsr()
f.close()
adata = sc.AnnData(X)
adata.obs_names = barcodes
adata.var_names = names
adata.var_names_make_unique()
print("raw:", adata.shape)

# 2) subsample
rng = np.random.default_rng(123)
keep = rng.choice(adata.n_obs, size=N_CELLS, replace=False)
adata = adata[keep].copy()
print("subsampled:", adata.shape)

# 3) cluster annotation (clMidwayPr)
cell2type = {}
with gzip.open(CLUSTER, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split(",")
    icell, ityp = hdr.index("sampleID"), hdr.index("clMidwayPr")
    for line in fh:
        p = line.rstrip("\n").split(",")
        if len(p) > ityp:
            cell2type[p[icell]] = p[ityp]
adata.obs["clMidwayPr"] = [cell2type.get(c, "Unknown") for c in adata.obs_names]
# drop unknown, keep typed cells
adata = adata[adata.obs["clMidwayPr"] != "Unknown"].copy()
print("typed cells:", adata.shape, "| types:", sorted(adata.obs["clMidwayPr"].unique()))

# 4) HVG + PCA embedding, keep FULL-gene raw counts in .X.
#    CellOracle does its own PCA/KNN imputation internally, so scanpy's
#    neighbors graph is unnecessary — and pynndescent hits a numba 0.60
#    parfor bug on Windows. X_pca is only read as an embedding placeholder.
raw_counts = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat")
adata_hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata_hvg, max_value=10)
sc.tl.pca(adata_hvg, svd_solver="arpack", n_comps=50)
adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"].copy()
adata.uns["hvg"] = {"n_top_genes": 3000, "flavor": "seurat"}
# CellOracle expects raw counts in .X
adata.X = raw_counts
adata.write(OUT)
print("saved", OUT, "| genes:", adata.n_vars, "| cells:", adata.n_obs)
