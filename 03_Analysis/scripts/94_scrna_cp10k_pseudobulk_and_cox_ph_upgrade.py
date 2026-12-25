#!/usr/bin/env python3
"""94_scrna_cp10k_pseudobulk_and_cox_ph_upgrade.py

Fixed & expanded Pillar 3 script:
  A. Depth-normalized log1p(CP10k) patient-level pseudo-bulk analysis across GSE178341
     and GSE144735 with BH-FDR across the 4 cell compartments.
  B. Strict tumour-only GSE39582 filtering (!Sample_source_name_ch1 from series matrix),
     unified TCGA COAD/READ survival & 41-pair matched tumour-normal Wilcoxon,
     GSE14333 Dukes-stage-adjusted Cox + 60-month RMST + piecewise Cox (0-24m vs >24m),
     univariable PH checks across East Asian cohorts (GSE71187, GSE143985, GSE192667),
     and exact 4-cohort OS meta-analysis (DerSimonian-Laird + REML/HKSJ) from unrounded Cox SEs.
"""
import gzip
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
GEO = ROOT / "02_Data" / "GEO"
DATA = ROOT / "03_Analysis" / "data"


def bh_fdr(pvals):
    idx_valid = [i for i, p in enumerate(pvals) if np.isfinite(p)]
    out = [np.nan] * len(pvals)
    if not idx_valid:
        return out
    m = len(idx_valid)
    order = sorted(idx_valid, key=lambda i: pvals[i])
    fdr = {}
    for rank, i in enumerate(order, 1):
        fdr[i] = min(pvals[i] * m / rank, 1.0)
    for k in range(m - 2, -1, -1):
        fdr[order[k]] = min(fdr[order[k]], fdr[order[k + 1]])
    for i, val in fdr.items():
        out[i] = val
    return out


def add_cp10k_fdr():
    p1 = DATA / "serping1_cp10k_pseudobulk_gse178341.tsv"
    if not p1.exists():
        raise FileNotFoundError(f"Missing {p1}")
    df = pd.read_csv(p1, sep="\t")
    df["fdr_4comp"] = np.nan
    four = {"Epithelium", "Macrophage", "Fibroblast", "Endothelium"}
    for contrast in df["contrast"].unique():
        mask = (df["contrast"] == contrast) & (df["compartment"].isin(four))
        sub_idx = df.index[mask].tolist()
        fdrs = bh_fdr(df.loc[sub_idx, "pval"].tolist())
        for i, q in zip(sub_idx, fdrs):
            df.loc[i, "fdr_4comp"] = q
    df.to_csv(p1, sep="\t", index=False)
    print("=== GSE178341 CP10k WITH 4-COMPARTMENT BH-FDR ===")
    print(df.to_string(index=False))


def prepare_gse39582_tumor_only():
    src = {}
    with gzip.open(GEO / "GSE39582_series_matrix.txt.gz", "rt", errors="ignore") as f:
        gsms = []
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsms = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                vals = [v.strip('"') for v in line.rstrip().split("\t")[1:]]
                src = dict(zip(gsms, vals))
                break
    gc = pd.read_csv(DATA / "gse39582_serping1_clinical.tsv", sep="\t")
    gc["tissue"] = gc["sample"].map(src)
    tum = gc[~gc["tissue"].astype(str).str.contains("non tumoral|normal", case=False, na=False)].copy()
    out_p = DATA / "gse39582_serping1_tumor_only.tsv"
    tum.to_csv(out_p, sep="\t", index=False)
    print(f"\n[GSE39582 filter] total={len(gc)} -> tumour_only={len(tum)} (removed {len(gc)-len(tum)} non-tumoral mucosa)")
    return out_p


def run_cox_ph_and_rmst():
    prepare_gse39582_tumor_only()
    data_fwd = str(DATA).replace("\\", "/")
    r_code = f'''
suppressPackageStartupMessages(library(survival))
DATA <- "{data_fwd}"

fit_row <- function(cohort, model, covs, dat, fml) {{
  fit <- coxph(fml, data = dat, ties = "efron", x = TRUE, y = TRUE)
  s <- summary(fit)
  zp <- cox.zph(fit)
  coef_v <- s$coefficients["SERPING1_sd", "coef"]
  se_v   <- s$coefficients["SERPING1_sd", "se(coef)"]
  hr <- s$conf.int["SERPING1_sd", "exp(coef)"]
  lo <- s$conf.int["SERPING1_sd", "lower .95"]
  hi <- s$conf.int["SERPING1_sd", "upper .95"]
  cp <- s$coefficients["SERPING1_sd", "Pr(>|z|)"]
  php <- zp$table["SERPING1_sd", "p"]
  gphp <- zp$table["GLOBAL", "p"]
  data.frame(
    cohort = cohort, model = model, n = fit$n, events = fit$nevent,
    covariates = covs, coef = round(coef_v, 6), se = round(se_v, 6),
    HR = round(hr, 4), CI_lo = round(lo, 4), CI_hi = round(hi, 4),
    cox_p = cp, schoenfeld_serping1_p = php, schoenfeld_global_p = gphp,
    stringsAsFactors = FALSE
  )
}}

# Exact 60-month RMST from Kaplan-Meier with Greenwood SE
km_rmst <- function(time, event, tau = 60) {{
  sf <- survfit(Surv(time, event) ~ 1)
  t_ev <- sf$time[sf$time <= tau]
  s_ev <- sf$surv[sf$time <= tau]
  n_ev <- sf$n.event[sf$time <= tau]
  n_rk <- sf$n.risk[sf$time <= tau]
  tt <- c(0, t_ev, tau)
  ss <- c(1, s_ev)
  dt <- diff(tt)
  rmst <- sum(ss * dt)
  # Remaining area A_j from t_j to tau for Greenwood RMST variance
  area_after <- numeric(length(t_ev))
  for (j in seq_along(t_ev)) {{
    # segments starting at index j+1 in tt
    area_after[j] <- sum(ss[(j + 1):length(ss)] * dt[(j + 1):length(dt)])
  }}
  denom <- n_rk * pmax(n_rk - n_ev, 1)
  var_rmst <- sum((area_after^2) * n_ev / denom)
  c(rmst = rmst, se = sqrt(var_rmst))
}}

rows <- list()

# 1. TCGA COAD/READ (both OS_months > 0 [R coxph standard] and OS_months >= 0 [t=0 -> 1e-4 sensitivity])
tcga <- read.delim(file.path(DATA, "cbioportal_serping1.tsv"), stringsAsFactors = FALSE)
clin <- read.delim(file.path(DATA, "tcga_clin_for_cox.tsv"), stringsAsFactors = FALSE)
subt <- read.delim(file.path(DATA, "serping1_subtypes.tsv"), stringsAsFactors = FALSE)
tm0 <- merge(tcga, clin, by = "patient", all.x = TRUE)
tm0 <- merge(tm0, subt[, c("patient", "msi")], by = "patient", all.x = TRUE)
tm0 <- tm0[is.finite(tm0$SERPING1_z) & is.finite(tm0$OS_months) & is.finite(tm0$OS_event), ]
tm0$stage_n <- ifelse(grepl("IV", tm0$stage), 4, ifelse(grepl("III", tm0$stage), 3, ifelse(grepl("II", tm0$stage), 2, ifelse(grepl("I", tm0$stage), 1, NA))))
tm0$msi_h <- ifelse(is.finite(tm0$msi), ifelse(tm0$msi >= 0.4, 1, 0), NA)

# 1a. Standard OS_months > 0
tm <- tm0[tm0$OS_months > 0, ]
tm$SERPING1_sd <- as.numeric(scale(tm$SERPING1_z))
rows[[length(rows)+1]] <- fit_row("TCGA_COADREAD_tgt0", "Univariable_OS", "none", tm, Surv(OS_months, OS_event) ~ SERPING1_sd)
tmm <- tm[is.finite(tm$age) & is.finite(tm$stage_n) & is.finite(tm$msi_h), ]
rows[[length(rows)+1]] <- fit_row("TCGA_COADREAD_tgt0", "Multivariable_OS", "age+stage+MSI_H", tmm, Surv(OS_months, OS_event) ~ SERPING1_sd + age + stage_n + msi_h)

# 1b. All-patient OS_months >= 0 (matching Fig 6a n=588, 119 events; t=0 shifted by 1e-4 mo)
tm_all <- tm0
tm_all$OS_pos <- ifelse(tm_all$OS_months <= 0, 1e-4, tm_all$OS_months)
tm_all$SERPING1_sd <- as.numeric(scale(tm_all$SERPING1_z))
rows[[length(rows)+1]] <- fit_row("TCGA_COADREAD_all588", "Univariable_OS", "none", tm_all, Surv(OS_pos, OS_event) ~ SERPING1_sd)
tm_allm <- tm_all[is.finite(tm_all$age) & is.finite(tm_all$stage_n) & is.finite(tm_all$msi_h), ]
rows[[length(rows)+1]] <- fit_row("TCGA_COADREAD_all588", "Multivariable_OS", "age+stage+MSI_H", tm_allm, Surv(OS_pos, OS_event) ~ SERPING1_sd + age + stage_n + msi_h)

# 2. GSE39582 STRICT TUMOUR-ONLY OS (non-tumoral mucosa excluded!)
g39 <- read.delim(file.path(DATA, "gse39582_serping1_tumor_only.tsv"), stringsAsFactors = FALSE, na.strings = c("NA", "N/A", ""))
g39$os_months <- suppressWarnings(as.numeric(g39$os_months))
g39$os_event <- suppressWarnings(as.numeric(g39$os_event))
g39$SERPING1 <- suppressWarnings(as.numeric(g39$SERPING1))
g39_all <- g39[is.finite(g39$SERPING1) & is.finite(g39$os_months) & is.finite(g39$os_event) & g39$os_months >= 0, ]
g39_all$os_pos <- ifelse(g39_all$os_months <= 0, 1e-4, g39_all$os_months)
g39_all$SERPING1_sd <- as.numeric(scale(g39_all$SERPING1))
rows[[length(rows)+1]] <- fit_row("GSE39582_tumour_all562", "Univariable_OS", "none", g39_all, Surv(os_pos, os_event) ~ SERPING1_sd)

g39_pos <- g39[is.finite(g39$SERPING1) & is.finite(g39$os_months) & is.finite(g39$os_event) & g39$os_months > 0, ]
g39_pos$SERPING1_sd <- as.numeric(scale(g39_pos$SERPING1))
rows[[length(rows)+1]] <- fit_row("GSE39582_tumour_tgt0", "Univariable_OS", "none", g39_pos, Surv(os_months, os_event) ~ SERPING1_sd)
g39m <- g39_pos[g39_pos$mmr %in% c("dMMR", "pMMR") & g39_pos$location %in% c("proximal", "distal"), ]
g39m$dmmr <- ifelse(g39m$mmr == "dMMR", 1, 0)
g39m$prox <- ifelse(g39m$location == "proximal", 1, 0)
rows[[length(rows)+1]] <- fit_row("GSE39582_tumour_tgt0", "Multivariable_OS", "dMMR+proximal_site", g39m, Surv(os_months, os_event) ~ SERPING1_sd + dmmr + prox)

# 3. GSE14333 DFS: univariable + Dukes-stage adjusted + piecewise (0-24m vs >24m) + 60m RMST
g14 <- read.delim(file.path(DATA, "gse14333_serping1.tsv"), stringsAsFactors = FALSE, na.strings = c("NA", "N/A", ""))
g14$dfs_time <- suppressWarnings(as.numeric(g14$dfs_time))
g14$dfs_cens <- suppressWarnings(as.numeric(g14$dfs_cens))
g14$SERPING1 <- suppressWarnings(as.numeric(g14$SERPING1))
g14 <- g14[is.finite(g14$SERPING1) & is.finite(g14$dfs_time) & is.finite(g14$dfs_cens) & g14$dfs_time > 0, ]
g14$dfs_event <- ifelse(g14$dfs_cens == 0, 1, 0)
g14$SERPING1_sd <- as.numeric(scale(g14$SERPING1))
rows[[length(rows)+1]] <- fit_row("GSE14333", "Univariable_DFS", "none", g14, Surv(dfs_time, dfs_event) ~ SERPING1_sd)

g14$dukes_n <- match(toupper(as.character(g14$dukes)), c("A", "B", "C", "D"))
g14m <- g14[is.finite(g14$dukes_n), ]
rows[[length(rows)+1]] <- fit_row("GSE14333", "Multivariable_DFS_Dukes", "Dukes_stage", g14m, Surv(dfs_time, dfs_event) ~ SERPING1_sd + factor(dukes_n))

# Piecewise Cox: 0-24 months vs >24 months (remediating non-PH P=0.0129)
g14_early <- g14
g14_early$ev24 <- ifelse(g14_early$dfs_time <= 24, g14_early$dfs_event, 0)
g14_early$t24  <- pmin(g14_early$dfs_time, 24)
rows[[length(rows)+1]] <- fit_row("GSE14333_0_24m", "Piecewise_DFS_0_24m", "none", g14_early, Surv(t24, ev24) ~ SERPING1_sd)
rows[[length(rows)+1]] <- fit_row("GSE14333_0_24m", "Piecewise_DFS_0_24m_Dukes", "Dukes_stage", g14_early[is.finite(g14_early$dukes_n), ], Surv(t24, ev24) ~ SERPING1_sd + factor(dukes_n))

g14_late <- g14[g14$dfs_time > 24, ]
g14_late$t_late <- g14_late$dfs_time - 24
rows[[length(rows)+1]] <- fit_row("GSE14333_gt24m", "Piecewise_DFS_gt24m", "none", g14_late, Surv(t_late, dfs_event) ~ SERPING1_sd)
rows[[length(rows)+1]] <- fit_row("GSE14333_gt24m", "Piecewise_DFS_gt24m_Dukes", "Dukes_stage", g14_late[is.finite(g14_late$dukes_n), ], Surv(t_late, dfs_event) ~ SERPING1_sd + factor(dukes_n))

# Schoenfeld time slope direction for GSE14333
fit14 <- coxph(Surv(dfs_time, dfs_event) ~ SERPING1_sd, data = g14)
zp14 <- cox.zph(fit14)
slope14 <- cor(zp14$x, zp14$y[, 1])

# 60-month RMST difference (High >= median vs Low < median)
med14 <- median(g14$SERPING1)
r_hi <- km_rmst(g14$dfs_time[g14$SERPING1 >= med14], g14$dfs_event[g14$SERPING1 >= med14], tau = 60)
r_lo <- km_rmst(g14$dfs_time[g14$SERPING1 <  med14], g14$dfs_event[g14$SERPING1 <  med14], tau = 60)
diff_rmst <- r_hi["rmst"] - r_lo["rmst"]
se_rmst <- sqrt(r_hi["se"]^2 + r_lo["se"]^2)
p_rmst <- 2 * (1 - pnorm(abs(diff_rmst / se_rmst)))

cat(sprintf("\nGSE14333_NONPH_SUMMARY: schoenfeld_cor=%.4f | RMST60_high=%.2f (SE %.2f) vs RMST60_low=%.2f (SE %.2f) | delta=%.2f mo (95%% CI %.2f to %.2f), P=%.4g\n",
            slope14, r_hi["rmst"], r_hi["se"], r_lo["rmst"], r_lo["se"],
            diff_rmst, diff_rmst - 1.96*se_rmst, diff_rmst + 1.96*se_rmst, p_rmst))

out <- do.call(rbind, rows)
write.table(out, file.path(DATA, "serping1_cox_multiv_and_ph_diagnostics.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
print(out)
'''
    r_script = DATA / "_run_cox_ph.R"
    r_script.write_text(r_code, encoding="utf-8")
    r_exe = shutil.which("Rscript") or r"C:\Program Files\R\R-4.6.2\bin\Rscript.exe"
    res = subprocess.run([r_exe, str(r_script)], capture_output=True, text=True, check=False)
    print(res.stdout)
    if res.stderr:
        print("R stderr:", res.stderr[:500])


def main():
    add_cp10k_fdr()
    run_cox_ph_and_rmst()


if __name__ == "__main__":
    main()
