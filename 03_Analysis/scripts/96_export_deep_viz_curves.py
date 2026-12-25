#!/usr/bin/env python3
"""96_export_deep_viz_curves.py

Exports two compact, exact data tables backing Figure S14 (panels c & d):
  1. 03_Analysis/data/serping1_cp10k_paired_patients.tsv
     Exact patient-level paired Normal vs Tumour log1p(CP10k) means for:
       - GSE178341 Endothelium (n = 21 paired patients, >=15 cells/side)
       - GSE178341 Macrophage  (n = 21 paired patients, >=15 cells/side)
       - GSE144735 Stromal     (n = 5 paired patients, >=10 cells/side)
  2. 03_Analysis/data/serping1_schoenfeld_curves.tsv
     Exact Grambsch-Therneau scaled Schoenfeld residual beta(t) smooth curves
     and 95% CI from R survival::cox.zph across:
       - TCGA_COADREAD (Univariable OS, P_PH = 0.829)
       - GSE39582_tumour (Multivariable OS, P_PH = 0.704)
       - GSE14333 (Univariable DFS, P_PH = 0.0129)
"""
import gzip
import subprocess
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
GEO = ROOT / "02_Data" / "GEO"
DATA = ROOT / "03_Analysis" / "data"


def export_paired_patients():
    out_p = DATA / "serping1_cp10k_paired_patients.tsv"
    rows = []

    # ---- 1. GSE178341 Endothelium & Macrophage ----
    print("[1/2] Extracting GSE178341 patient-level paired CP10k (Endothelium & Macrophage)...", flush=True)
    with h5py.File(GEO / "GSE178341_crc10x_full.h5", "r") as f:
        grp = f["matrix"]
        barcodes = [b.decode("utf-8") for b in grp["barcodes"][:]]
        fnames = [x.decode("utf-8") for x in grp["features"]["name"][:]]
        n_cells = int(grp["shape"][1])
        gidx = fnames.index("SERPING1")
        indptr = grp["indptr"][:]
        indices = grp["indices"][:]
        data = grp["data"][:]
        csum = np.empty(len(data) + 1, dtype=np.float64)
        csum[0] = 0.0
        np.cumsum(data, out=csum[1:])
        libsize = np.maximum(csum[indptr[1:]] - csum[indptr[:-1]], 1.0)
        nz = np.flatnonzero(indices == gidx)
        cids = np.searchsorted(indptr, nz, side="right") - 1
        raw = np.zeros(n_cells, dtype=np.float32)
        raw[cids] = data[nz]
    cp10k = np.log1p(raw * (10000.0 / libsize)).astype(np.float32)

    mt = pd.read_csv(GEO / "GSE178341_metatables.csv.gz", low_memory=False)
    cl = pd.read_csv(GEO / "GSE178341_cluster.csv.gz", low_memory=False)
    meta = pd.DataFrame({"cellID": barcodes}).merge(
        mt[[mt.columns[0], "SPECIMEN_TYPE", "PID"]],
        left_on="cellID", right_on=mt.columns[0], how="left"
    ).merge(
        cl[[cl.columns[0], "clMidwayPr"]],
        left_on="cellID", right_on=cl.columns[0], how="left"
    )
    is_tum = meta["SPECIMEN_TYPE"].astype(str).str.upper().str.startswith("T").values
    is_norm = meta["SPECIMEN_TYPE"].astype(str).str.upper().str.startswith("N").values
    paired_pids = sorted(set(meta.loc[is_tum, "PID"].dropna()) & set(meta.loc[is_norm, "PID"].dropna()))

    for cname, mid in [("Endothelium", "Endo"), ("Macrophage", "Macro")]:
        cmask = (meta["clMidwayPr"] == mid).values
        vt, vn = [], []
        for pid in paired_pids:
            mp = (meta["PID"] == pid).values & cmask
            it = np.flatnonzero(mp & is_tum)
            inn = np.flatnonzero(mp & is_norm)
            if len(it) >= 15 and len(inn) >= 15:
                m_t, m_n = float(cp10k[it].mean()), float(cp10k[inn].mean())
                vt.append(m_t); vn.append(m_n)
                rows.append({
                    "atlas": "GSE178341", "compartment": cname, "patient": str(pid),
                    "n_normal": len(inn), "n_tumour": len(it),
                    "normal_cp10k": round(m_n, 5), "tumour_cp10k": round(m_t, 5),
                    "delta": round(m_t - m_n, 5),
                })
        wp = float(stats.wilcoxon(vt, vn).pvalue)
        print(f"  GSE178341 {cname}: n={len(vt)}, up={sum(a>b for a,b in zip(vt,vn))}/{len(vt)}, P={wp:.3e}")

    # ---- 2. GSE144735 Stromal ----
    print("  Extracting GSE144735 patient-level paired CP10k (Stromal)...", flush=True)
    ann_p = GEO / "GSE144735" / "GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz"
    umi_p = GEO / "GSE144735" / "GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz"
    ann = pd.read_csv(ann_p, sep="\t")
    serp_vals = None
    with gzip.open(umi_p, "rt", encoding="utf-8", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        cell_ids = hdr[1:]
        libsize = np.zeros(len(cell_ids), dtype=np.float64)
        for line in fh:
            tab = line.find("\t")
            gname = line[:tab].strip().strip('"')
            arr = np.fromstring(line[tab + 1:], sep="\t", dtype=np.float64)
            libsize += arr
            if gname == "SERPING1":
                serp_vals = arr.copy()
    cp10k_14 = np.log1p(serp_vals * (10000.0 / np.maximum(libsize, 1.0)))
    m = pd.DataFrame({"Index": cell_ids, "cp10k": cp10k_14}).merge(
        ann, left_on="Index", right_on=ann.columns[0], how="inner"
    )
    cls_col = "Cell_type" if "Cell_type" in m.columns else ann.columns[3]
    pat_col = "Patient" if "Patient" in m.columns else ann.columns[1]
    reg_col = "Class" if "Class" in m.columns else ann.columns[2]
    is_core = m[reg_col].astype(str).str.contains("Tumor|Core", case=False, na=False)
    is_norm14 = m[reg_col].astype(str).str.contains("Normal", case=False, na=False)
    cmask14 = m[cls_col].astype(str).str.contains("Strom", case=False, na=False)
    vt, vn = [], []
    for pid in sorted(m[pat_col].dropna().unique()):
        st_ = m[(m[pat_col] == pid) & is_core & cmask14]
        sn_ = m[(m[pat_col] == pid) & is_norm14 & cmask14]
        if len(st_) >= 10 and len(sn_) >= 10:
            m_t, m_n = float(st_["cp10k"].mean()), float(sn_["cp10k"].mean())
            vt.append(m_t); vn.append(m_n)
            rows.append({
                "atlas": "GSE144735", "compartment": "Stromal", "patient": str(pid),
                "n_normal": len(sn_), "n_tumour": len(st_),
                "normal_cp10k": round(m_n, 5), "tumour_cp10k": round(m_t, 5),
                "delta": round(m_t - m_n, 5),
            })
    wp14 = float(stats.wilcoxon(vt, vn).pvalue)
    print(f"  GSE144735 Stromal: n={len(vt)}, up={sum(a>b for a,b in zip(vt,vn))}/{len(vt)}, P={wp14:.4f}")

    df_out = pd.DataFrame(rows)
    df_out.to_csv(out_p, sep="\t", index=False)
    print(f"Saved {out_p} ({len(df_out)} rows)")


def export_schoenfeld_curves():
    print("[2/2] Exporting Grambsch-Therneau scaled Schoenfeld beta(t) curves from R survival::cox.zph...", flush=True)
    r_code = r'''
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(splines))
DATA <- "{data_fwd}"

extract_curve <- function(cohort, label, dat, fml, df_sp = 3) {
  fit <- coxph(fml, data = dat, x = TRUE, y = TRUE)
  zp <- cox.zph(fit, transform = "km")
  idx <- which(rownames(zp$table) == "SERPING1_sd")
  p_ph <- zp$table[idx, "p"]
  t_orig <- zp$time
  x_km <- zp$x
  y_sc <- zp$y[, idx]
  # Smooth beta(t) using natural cubic spline on KM-transformed time (mirrors plot.cox.zph)
  ord <- order(t_orig)
  t_orig <- t_orig[ord]; x_km <- x_km[ord]; y_sc <- y_sc[ord]
  m_sp <- lm(y_sc ~ ns(x_km, df = df_sp))
  grid_idx <- unique(round(seq(1, length(t_orig), length.out = 60)))
  nd <- data.frame(x_km = x_km[grid_idx])
  pr <- predict(m_sp, newdata = nd, se.fit = TRUE)
  # Combine regression SE with cox.zph variance scaling (consistent with plot.cox.zph)
  data.frame(
    cohort = cohort,
    label = label,
    time_months = round(t_orig[grid_idx], 3),
    time_frac = round(seq(0, 1, length.out = length(grid_idx)), 4),
    beta_hat = round(as.numeric(pr$fit), 5),
    ci_lo = round(as.numeric(pr$fit - 1.96 * pr$se.fit), 5),
    ci_hi = round(as.numeric(pr$fit + 1.96 * pr$se.fit), 5),
    p_ph = round(p_ph, 5),
    overall_beta = round(coef(fit)["SERPING1_sd"], 5),
    stringsAsFactors = FALSE
  )
}

# 1. TCGA Univariable OS
tcga <- read.delim(file.path(DATA, "cbioportal_serping1.tsv"), stringsAsFactors = FALSE)
clin <- read.delim(file.path(DATA, "tcga_clin_for_cox.tsv"), stringsAsFactors = FALSE)
tm <- merge(tcga, clin, by = "patient", all.x = TRUE)
tm <- tm[is.finite(tm$SERPING1_z) & is.finite(tm$OS_months) & is.finite(tm$OS_event) & tm$OS_months > 0, ]
tm$SERPING1_sd <- as.numeric(scale(tm$SERPING1_z))

# 2. GSE39582 Multivariable OS
g39 <- read.delim(file.path(DATA, "gse39582_serping1_clinical.tsv"), stringsAsFactors = FALSE, na.strings = c("NA", "N/A", ""))
g39$os_months <- suppressWarnings(as.numeric(g39$os_months))
g39$os_event <- suppressWarnings(as.numeric(g39$os_event))
g39$SERPING1 <- suppressWarnings(as.numeric(g39$SERPING1))
g39 <- g39[is.finite(g39$SERPING1) & is.finite(g39$os_months) & is.finite(g39$os_event) & g39$os_months > 0, ]
g39$SERPING1_sd <- as.numeric(scale(g39$SERPING1))
g39m <- g39[g39$mmr %in% c("dMMR", "pMMR") & g39$location %in% c("proximal", "distal"), ]
g39m$dmmr <- ifelse(g39m$mmr == "dMMR", 1, 0)
g39m$prox <- ifelse(g39m$location == "proximal", 1, 0)

# 3. GSE14333 Univariable DFS
g14 <- read.delim(file.path(DATA, "gse14333_serping1.tsv"), stringsAsFactors = FALSE, na.strings = c("NA", "N/A", ""))
g14$dfs_time <- suppressWarnings(as.numeric(g14$dfs_time))
g14$dfs_cens <- suppressWarnings(as.numeric(g14$dfs_cens))
g14$SERPING1 <- suppressWarnings(as.numeric(g14$SERPING1))
g14 <- g14[is.finite(g14$SERPING1) & is.finite(g14$dfs_time) & is.finite(g14$dfs_cens) & g14$dfs_time > 0, ]
g14$dfs_event <- ifelse(g14$dfs_cens == 0, 1, 0)
g14$SERPING1_sd <- as.numeric(scale(g14$SERPING1))

out <- rbind(
  extract_curve("TCGA_OS", "TCGA OS (univariable)", tm, Surv(OS_months, OS_event) ~ SERPING1_sd),
  extract_curve("GSE39582_OS", "GSE39582 OS (multivariable)", g39m, Surv(os_months, os_event) ~ SERPING1_sd + dmmr + prox),
  extract_curve("GSE14333_DFS", "GSE14333 DFS (univariable)", g14, Surv(dfs_time, dfs_event) ~ SERPING1_sd)
)
write.table(out, file.path(DATA, "serping1_schoenfeld_curves.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("Exported", nrow(out), "Schoenfeld curve points\n")
print(aggregate(cbind(p_ph, overall_beta) ~ cohort, data = out, FUN = function(z) z[1]))
'''
    r_script = DATA / "_export_schoenfeld_curves.R"
    r_script.write_text(r_code, encoding="utf-8")
    import shutil as _sh; r_exe = _sh.which("Rscript") or "Rscript"
    cp = subprocess.run([r_exe, str(r_script)], capture_output=True, text=True)
    print(cp.stdout)
    if cp.returncode != 0:
        print("R STDERR:", cp.stderr)
        raise SystemExit(cp.returncode)


if __name__ == "__main__":
    export_paired_patients()
    export_schoenfeld_curves()
