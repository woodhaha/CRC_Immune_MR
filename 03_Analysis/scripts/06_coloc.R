## SERPING1 -> CRC 共定位（coloc.abf）
suppressMessages({library(coloc); library(data.table)})

d <- fread("03_Analysis/data/coloc_serping1.tsv")
snp <- paste(d$CHR, d$POS, sep = ":")

d1 <- list(snp = snp, pvalues = d$p_pqtl, N = 3965,
           MAF = pmin(d$eaf_pqtl, 1 - d$eaf_pqtl),
           beta = d$beta_pqtl, varbeta = d$se_pqtl^2, type = "quant")
d2 <- list(snp = snp, pvalues = d$p_crc, N = 167691,
           MAF = pmin(d$eaf_crc, 1 - d$eaf_crc),
           beta = d$beta_crc, varbeta = d$se_crc^2, type = "cc", s = 8305/167691)

res <- coloc.abf(d1, d2)
cat("=== SERPING1 -> CRC 共定位 ===\n")
cat("SNP 数:", nrow(d), "\n")
print(res$summary)
