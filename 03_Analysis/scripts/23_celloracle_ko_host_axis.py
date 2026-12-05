#!/usr/bin/env python3
"""CellOracle virtual KO for host-axis paper: FXR (NR1H4) + NFKB1.

NR1H4 (nuclear receptor) and NFKB1 are both TFs -> perturb directly (no Layer 1 needed).
Readout = 24-gene host-axis panel + Wnt/barrier/differentiation genes.

delta_X = simulated_count - imputed_count (post-KO). NEGATIVE = TF activates target;
POSITIVE = TF represses target.

Outputs (F:/Researching/CRC_Microbiota/03_Analysis/host_axis):
  celloracle_ko_delta_FXR.tsv     per-cell delta_X for readout genes (KO FXR)
  celloracle_ko_delta_NFKB1.tsv   per-cell delta_X for readout genes (KO NFKB1)
  celloracle_ko_summary.tsv       mean | per-cluster delta_X for all readout genes
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co

H5AD = "03_Analysis/data/gse178341_celloracle.h5ad"
OUT = "F:/Researching/CRC_Microbiota/03_Analysis/host_axis"
KOS = ["NR1H4", "NFKB1"]  # FXR, NFKB1

PANEL = ["FFAR2","FFAR3","HCAR2","NR1H4","GPBAR1","NR1I2","TLR2","TLR4","TLR5","TLR9",
         "OCLN","TJP1","CLDN1","CLDN2","CLDN4","NOD2","MYD88","NFKB1","AHR",
         "IL6","TNF","CXCL8","CDKN2A","REG4"]
# FXR KO downstream (Wnt/barrier/differentiation) + NFKB1 KO downstream (inflammation)
PATHWAY = ["CTNNB1","MYC","CCND1","AXIN2","LEF1","TCF7","CDX2","VIL1","KRT20","MUC2","IL1B"]

def log(*a):
    print(*a, flush=True)

adata = sc.read_h5ad(H5AD)
base_GRN = co.data.load_human_promoter_base_GRN()
tf_cols = [c for c in base_GRN.columns if c not in ("peak_id", "gene_short_name")]
tf_in_adata = [g for g in tf_cols if g in adata.var_names]
log("base GRN TFs in adata:", len(tf_in_adata), "| NR1H4 is TF:", "NR1H4" in tf_cols,
    "| NFKB1 is TF:", "NFKB1" in tf_cols)

readout = sorted(set(PANEL) | set(PATHWAY))
keep = sorted(set(adata.var_names[adata.var.highly_variable]) | set(KOS) | set(readout) | set(tf_in_adata))
adata = adata[:, keep].copy()
log("genes for GRN:", adata.n_vars, "| readout present:", sum(g in adata.var_names for g in readout))

oracle = co.Oracle()
oracle.import_anndata_as_raw_count(adata, cluster_column_name="clMidwayPr", embedding_name="X_pca")
oracle.perform_PCA()
oracle.knn_imputation(n_pca_dims=40, k=30, balanced=True, b_sight=240, b_maxl=120, n_jobs=8)
oracle.import_TF_data(TF_info_matrix=base_GRN)
oracle.fit_GRN_for_simulation(alpha=1, GRN_unit="cluster")
log("fit_GRN done")

for tf in KOS:
    log(f"  {tf}: in_high_var={tf in oracle.high_var_genes}, in_active={tf in oracle.active_regulatory_genes}")

# force into perturbable set
for tf in KOS:
    if tf not in oracle.high_var_genes:
        oracle.high_var_genes = list(oracle.high_var_genes) + [tf]
    if tf not in oracle.active_regulatory_genes:
        oracle.active_regulatory_genes = list(oracle.active_regulatory_genes) + [tf]

clusters = oracle.adata.obs["clMidwayPr"].values
summary_rows = []
for tf in KOS:
    oracle.simulate_shift(perturb_condition={tf: 0.0}, GRN_unit="cluster",
                          n_propagation=3, clip_delta_X=False)
    delta = pd.DataFrame(oracle.adata.layers["delta_X"].copy(),
                         index=oracle.adata.obs_names, columns=oracle.adata.var_names)
    cols = [g for g in readout if g in delta.columns]
    d = delta[cols]
    d.to_csv(os.path.join(OUT, f"celloracle_ko_delta_{tf}.tsv"), sep="\t")
    log(f"\n=== KO {tf}: mean delta_X across all cells (top 15 by |delta|) ===")
    m = d.mean().sort_values(key=lambda s: s.abs(), ascending=False)
    log(m.head(15).round(4).to_string())
    # summary per gene (mean + per-cluster)
    for g in cols:
        gm = d[g].groupby(clusters).mean()
        summary_rows.append({
            "KO": tf, "gene": g,
            "mean_delta_all": float(d[g].mean()),
            "mean_delta_Epi": float(gm.get("Epi", np.nan)),
            "mean_delta_Macro": float(gm.get("Macro", np.nan)),
            "mean_delta_Mono": float(gm.get("Mono", np.nan)),
            "top_cluster": str(gm.idxmax()),
            "top_cluster_delta": float(gm.max()),
        })

summ = pd.DataFrame(summary_rows)
summ.to_csv(os.path.join(OUT, "celloracle_ko_summary.tsv"), sep="\t", index=False)
log("\n=== KO FXR -> top downstream (Wnt/barrier) ===")
log(summ[(summ.KO == "NR1H4") & (summ.gene.isin(PATHWAY))]
    .sort_values("mean_delta_all", key=lambda s: s.abs(), ascending=False)
    [["gene","mean_delta_all","mean_delta_Epi"]].round(4).to_string(index=False))
log("\n=== KO NFKB1 -> top downstream (inflammation) ===")
log(summ[(summ.KO == "NFKB1") & (summ.gene.isin(["CXCL8","IL6","TNF","IL1B","TLR2","TLR4","NOD2","MYD88"]))]
    .sort_values("mean_delta_all", key=lambda s: s.abs(), ascending=False)
    [["gene","mean_delta_all","mean_delta_Macro","mean_delta_Mono"]].round(4).to_string(index=False))
log("\ndone. outputs ->", OUT)
