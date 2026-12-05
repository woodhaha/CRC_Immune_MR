## Stage 5 — SERPING1 在 CRC 的 TCGA 表达 + 生存（临床闭环）
suppressMessages({library(TCGAbiolinks); library(SummarizedExperiment); library(survival); library(survminer)})

setwd("F:/Researching/CRC_Immune_MR")

## 1) 表达（COAD + READ，STAR counts）
q.exp <- GDCquery(project = c("TCGA-COAD", "TCGA-READ"),
                  data.category = "Transcriptome Profiling",
                  data.type = "Gene Expression Quantification",
                  workflow.type = "STAR - Counts")
GDCdownload(q.exp, method = "api", files.per.chunk = 20)
exp <- GDCprepare(q.exp, summarizedExperiment = TRUE)
saveRDS(exp, "03_Analysis/data/tcga_coadread_exp.rds")

## 2) 临床
clin <- GDCquery_clinic(project = c("TCGA-COAD", "TCGA-READ"), type = "clinical")
saveRDS(clin, "03_Analysis/data/tcga_coadread_clin.rds")

## 3) SERPING1 提取
cnt <- assay(exp, "unstranded")   # STAR counts 主矩阵
genes <- rowData(exp)$gene_name
serg <- grep("^SERPING1$", genes)
if (length(serg) == 0) stop("SERPING1 未在表达矩阵中")
s <- cnt[serg, ]
cat("SERPING1 表达样本数:", length(s), "\n")
cat("SERPING1 表达中位:", median(s), "\n")

## 4) 肿瘤 vs 正常
stype <- exp$sample_type
tbl <- table(stype)
cat("样本类型:", paste(names(tbl), tbl, collapse = " / "), "\n")
if (sum(stype == "Solid Tissue Normal") > 0) {
  tt <- wilcox.test(s ~ stype)
  cat("肿瘤 vs 正常 Wilcoxon p =", tt$p.value, "\n")
  cat("肿瘤中位:", median(s[stype != "Solid Tissue Normal"]),
      " 正常中位:", median(s[stype == "Solid Tissue Normal"]), "\n")
}

## 5) 生存（KM 中位切分 + Cox）
clin <- clin[!is.na(clin$days_to_death) | !is.na(clin$days_to_last_follow_up), ]
clin$OS_time <- ifelse(is.na(clin$days_to_death), clin$days_to_last_follow_up, clin$days_to_death)
clin$OS_event <- ifelse(is.na(clin$days_to_death), 0, 1)
clin$bcr_patient_barcode <- substr(clin$submitter_id, 1, 12)

samp <- substr(colnames(exp), 1, 12)
names(s) <- samp
df <- data.frame(bcr_patient_barcode = names(s), SERPING1 = as.numeric(s))
m <- merge(clin, df, by = "bcr_patient_barcode")
m <- m[!is.na(m$SERPING1) & !is.na(m$OS_time), ]
m$grp <- ifelse(m$SERPING1 > median(m$SERPING1), "High", "Low")
cat("生存分析样本数:", nrow(m), "\n")

fit <- survfit(Surv(OS_time, OS_event) ~ grp, data = m)
cox <- coxph(Surv(OS_time, OS_event) ~ SERPING1, data = m)
cat("Cox HR (连续表达) =", exp(coef(cox)), " p =", summary(cox)$coefficients[5], "\n")
saveRDS(m, "03_Analysis/data/tcga_serping1_surv.rds")

pdf("03_Analysis/figures/SERPING1_KM.pdf", width = 5, height = 5)
print(ggsurvplot(fit, data = m, pval = TRUE, risk.table = TRUE,
                 title = "SERPING1 (TCGA COAD/READ)"))
dev.off()
cat("KM 图写出: 03_Analysis/figures/SERPING1_KM.pdf\n")
