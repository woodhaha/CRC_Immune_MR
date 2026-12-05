#!/usr/bin/env python3
"""CellOracle GRN inference + virtual KO for SERPING1 (secreted, non-TF).

Two layers (SERPING1 cannot be perturbed directly — it is not a TF):
  Layer 1 (GRN定位): get_links -> per-cluster TF->SERPING1 regulatory edges,
                     rank upstream TFs by |coef|.
  Layer 2 (敲除模拟): KO the strongest *perturbable* upstream TF and read the
                     predicted SERPING1 expression shift (delta_X).

Outputs (03_Analysis/data):
  serping1_upstream_tfs.tsv   all TF->SERPING1 edges across clusters
  serping1_delta_ko.tsv       per-cell SERPING1 delta_X under the KO
"""
import os, sys
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co

H5AD = "03_Analysis/data/gse178341_celloracle.h5ad"
OUTDIR = "03_Analysis/data"
GENE = "SERPING1"

def log(*a):
    print(*a, flush=True)

# 1) prepared adata (full genes, raw counts in .X)
adata = sc.read_h5ad(H5AD)
log("loaded:", adata.shape)

# 2) base GRN (pre-downloaded to ~/celloracle_data via aria2)
base_GRN = co.data.load_human_promoter_base_GRN()
tf_cols = [c for c in base_GRN.columns if c not in ("peak_id", "gene_short_name")]
tf_in_adata = [g for g in tf_cols if g in adata.var_names]
log("base GRN:", base_GRN.shape, "| TF genes in adata:", len(tf_in_adata))

# 3) gene subset for GRN: HVG + SERPING1 + base-GRN TFs (keeps GRN tractable)
hvg = list(adata.var_names[adata.var.highly_variable])
keep = sorted(set(hvg) | {GENE} | set(tf_in_adata))
adata = adata[:, keep].copy()
log("genes for GRN:", adata.n_vars, "| SERPING1 present:", GENE in adata.var_names)
if GENE not in adata.var_names:
    log("FATAL: SERPING1 not in HVG+TF gene set"); sys.exit(1)

# 4) oracle import + CellOracle's own PCA + KNN imputation
oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata, cluster_column_name="clMidwayPr",
                                   embedding_name="X_pca")
oracle.perform_PCA()
oracle.knn_imputation(n_pca_dims=40, k=30, balanced=True, b_sight=240, b_maxl=120, n_jobs=8)
log("PCA + KNN imputation done; imputed_count in layers")

# 5) import TF data
oracle.import_TF_data(TF_info_matrix=base_GRN)

# 6) Layer 1: GRN inference (per cluster)
links = oracle.get_links(cluster_name_for_GRN_unit="clMidwayPr",
                         alpha=10, verbose_level=1, n_jobs=8)

# 7) SERPING1 upstream TFs (unfiltered edges targeting SERPING1)
rows = []
for cl, df in links.links_dict.items():
    sub = df[df["target"] == GENE]
    if len(sub):
        sub = sub.copy(); sub["cluster"] = cl; rows.append(sub)
upstream = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
upstream.to_csv(os.path.join(OUTDIR, "serping1_upstream_tfs.tsv"), sep="\t", index=False)
log("SERPING1 upstream TF edges:", len(upstream))
if len(upstream):
    log(upstream.sort_values("coef_abs", ascending=False)
        .head(10)[["cluster", "source", "coef_mean", "coef_abs", "p"]].to_string())
else:
    log("FATAL: no upstream TF edge found for", GENE); sys.exit(1)

# 8) Layer 2: fit simulation GRN, pick a perturbable upstream TF
oracle.fit_GRN_for_simulation(alpha=1, GRN_unit="cluster")

perturbable = set(oracle.high_var_genes) & set(oracle.active_regulatory_genes)
log("perturbable TFs (high_var & active):", len(perturbable))

ranked = upstream.groupby("source")["coef_abs"].mean().sort_values(ascending=False)
top_tf = None
for tf in ranked.index:
    if tf in perturbable:
        top_tf = tf
        break
if top_tf is None:
    log("FATAL: none of SERPING1's upstream TFs is perturbable"); sys.exit(1)
log("top upstream TF to KO:", top_tf, "| mean|coef| =", round(float(ranked[top_tf]), 4))

# 9) KO simulation (set TF activity to 0)
oracle.simulate_shift(perturb_condition={top_tf: 0.0}, GRN_unit="cluster",
                      n_propagation=3, clip_delta_X=False)

# 10) read SERPING1 delta_X
delta = pd.DataFrame(oracle.adata.layers["delta_X"].copy(),
                     index=oracle.adata.obs_names, columns=oracle.adata.var_names)
d = delta[GENE]
d.to_csv(os.path.join(OUTDIR, "serping1_delta_ko.tsv"), sep="\t")
log(f"SERPING1 delta_X after KO of {top_tf} (per cell):")
log(d.describe().to_string())
log("done. output dir:", OUTDIR)
