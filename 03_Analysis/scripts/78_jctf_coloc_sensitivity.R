## JCTF (Japanese n=465) eQTL x BBJ CRC coloc.abf sensitivity — ancestry-matched but underpowered.
## Reuses 06_coloc.R settings. JCTF betas harmonized to BBJ EA in 77-prep (jctf_crc_coloc_matched.tsv).
suppressMessages({library(coloc); library(data.table)})

d <- fread("03_Analysis/data/jctf_crc_coloc_matched.tsv")
d1 <- list(snp = d$snp, pvalues = d$jP, N = 465,
           MAF = d$jmaf, beta = d$jbeta, varbeta = d$jse^2, type = "quant")
d2 <- list(snp = d$snp, pvalues = d$cP, N = 167691,
           MAF = d$cmaf, beta = d$cbeta, varbeta = d$cse^2, type = "cc", s = 8305/167691)

cat("=== JCTF eQTL x BBJ CRC coloc.abf (ancestry-matched sensitivity) ===\n")
cat("matched variants:", nrow(d), "\n")
res <- coloc.abf(d1, d2)
print(res$summary)
cat("\n--- prior sensitivity p12=1e-6 ---\n")
res2 <- coloc.abf(d1, d2, p12 = 1e-6)
print(res2$summary)

## cross-check: reproduce pQTL-layer PP.H4=86.4% with same implementation
p <- fread("03_Analysis/data/coloc_serping1.tsv")
snp <- paste(p$CHR, p$POS, sep = ":")
q1 <- list(snp = snp, pvalues = p$p_pqtl, N = 3965, MAF = pmin(p$eaf_pqtl, 1-p$eaf_pqtl),
           beta = p$beta_pqtl, varbeta = p$se_pqtl^2, type = "quant")
q2 <- list(snp = snp, pvalues = p$p_crc, N = 167691, MAF = pmin(p$eaf_crc, 1-p$eaf_crc),
           beta = p$beta_crc, varbeta = p$se_crc^2, type = "cc", s = 8305/167691)
cat("\n=== cross-check pQTL x CRC (expect PP.H4 ~ 0.864) ===\n")
print(coloc.abf(q1, q2)$summary)
