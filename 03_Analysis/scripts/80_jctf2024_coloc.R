## JCTF 2024 (Wang QS Nat Genet, n=1,019) eQTL x BBJ CRC coloc.abf — better-powered
## ancestry-matched sensitivity than the 2022 n=465 release. Betas harmonized to BBJ EA.
suppressMessages({library(coloc); library(data.table)})
d <- fread("03_Analysis/data/jctf2024_crc_coloc_matched.tsv")
d1 <- list(snp=d$snp, pvalues=d$jP, N=1019, MAF=d$jmaf, beta=d$jbeta, varbeta=d$jse^2, type="quant")
d2 <- list(snp=d$snp, pvalues=d$cP, N=167691, MAF=d$cmaf, beta=d$cbeta, varbeta=d$cse^2, type="cc", s=8305/167691)
cat("=== JCTF 2024 (n=1019) eQTL x BBJ CRC coloc.abf ===\n")
cat("matched variants:", nrow(d), "\n")
print(coloc.abf(d1, d2)$summary)
cat("\n--- p12=5e-6 ---\n"); print(coloc.abf(d1, d2, p12=5e-6)$summary)
cat("\n--- p12=1e-6 ---\n"); print(coloc.abf(d1, d2, p12=1e-6)$summary)
