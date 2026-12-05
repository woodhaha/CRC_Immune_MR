#!/usr/bin/env python3
"""KO simulation targeting the REAL top regulators STAT1/STAT3 (from Layer 1).

Layer 1 (19_celloracle_ko.py) showed STAT1/STAT3 are SERPING1's strongest
upstream TFs (IFN/JAK-STAT). CellOracle's simulate_shift refuses to perturb them
because they are not in `high_var_genes` (top-999 CV-vs-mean gate). Here we
re-run only the fast steps (import + PCA + KNN + fit_GRN, ~10 min; get_links is
NOT re-run) and force STAT1/STAT3 into the perturbable set.
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co

H5AD = "03_Analysis/data/gse178341_celloracle.h5ad"
OUTDIR = "03_Analysis/data"
GENE = "SERPING1"
KOS = ["STAT1", "STAT3"]

def log(*a):
    print(*a, flush=True)

adata = sc.read_h5ad(H5AD)
base_GRN = co.data.load_human_promoter_base_GRN()
tf_cols = [c for c in base_GRN.columns if c not in ("peak_id", "gene_short_name")]
tf_in_adata = [g for g in tf_cols if g in adata.var_names]
keep = sorted(set(adata.var_names[adata.var.highly_variable]) | {GENE} | set(tf_in_adata))
adata = adata[:, keep].copy()
log("genes:", adata.n_vars)

oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata, cluster_column_name="clMidwayPr",
                                   embedding_name="X_pca")
oracle.perform_PCA()
oracle.knn_imputation(n_pca_dims=40, k=30, balanced=True, b_sight=240, b_maxl=120, n_jobs=8)
oracle.import_TF_data(TF_info_matrix=base_GRN)
oracle.fit_GRN_for_simulation(alpha=1, GRN_unit="cluster")
log("fit_GRN done")

# diagnostics: why the top TFs were excluded
log("high_var_genes:", type(oracle.high_var_genes).__name__, len(oracle.high_var_genes))
log("active_regulatory_genes:", type(oracle.active_regulatory_genes).__name__, len(oracle.active_regulatory_genes))
for tf in KOS:
    log(f"  {tf}: in_high_var={tf in oracle.high_var_genes}, in_active={tf in oracle.active_regulatory_genes}")

# force into perturbable set
for tf in KOS:
    if tf not in oracle.high_var_genes:
        oracle.high_var_genes = list(oracle.high_var_genes) + [tf]
    if tf not in oracle.active_regulatory_genes:
        oracle.active_regulatory_genes = list(oracle.active_regulatory_genes) + [tf]

for tf in KOS:
    oracle.simulate_shift(perturb_condition={tf: 0.0}, GRN_unit="cluster",
                          n_propagation=3, clip_delta_X=False)
    delta = pd.DataFrame(oracle.adata.layers["delta_X"].copy(),
                         index=oracle.adata.obs_names, columns=oracle.adata.var_names)
    d = delta[GENE]
    d.to_csv(os.path.join(OUTDIR, f"serping1_delta_ko_{tf}.tsv"), sep="\t")
    log(f"\n=== KO {tf} -> {GENE} delta_X ===")
    log(d.describe().to_string())
    log("per-cluster mean delta_X:")
    log(d.groupby(oracle.adata.obs["clMidwayPr"].values).mean().sort_values().to_string())

log("\ndone")
