## coloc.susie (SuSiE-based colocalization) — addresses coloc.abf "one causal variant over 1.9Mb" concern
## LD from 1000G chr11 EAS-only subpanel (504 of 2504 samples; built by 06d_ld_compute.py, pop=EAS default), 4763 variants matched to VCF
suppressMessages({library(coloc); library(data.table)})
d <- fread("03_Analysis/data/coloc_serping1.tsv")
pc <- scan("03_Analysis/data/coloc_ld_clean_positions.txt", what=integer(), quiet=TRUE)
n <- length(pc)
R <- matrix(readBin("03_Analysis/data/coloc_ld_clean.bin", "double", n = n*n), n, n)
dsub <- d[match(pc, d$POS)]
stopifnot(nrow(dsub) == n)
snp <- paste(dsub$CHR, dsub$POS, sep=":")
colnames(R) <- snp; rownames(R) <- snp
d1 <- list(snp=snp, beta=dsub$beta_pqtl, varbeta=dsub$se_pqtl^2, N=3965, type="quant", MAF=pmin(dsub$eaf_pqtl,1-dsub$eaf_pqtl), LD=R)
d2 <- list(snp=snp, beta=dsub$beta_crc, varbeta=dsub$se_crc^2, N=167691, type="cc", s=8305/167691, MAF=pmin(dsub$eaf_crc,1-dsub$eaf_crc), LD=R)
cat("n variants:", n, "\n")
cat("running SuSiE ...\n")
S1 <- runsusie(d1, maxit=100)
cat("pQTL credible sets:", length(S1$sets$cs), "\n")
S2 <- runsusie(d2, maxit=100)
cat("CRC credible sets:", length(S2$sets$cs), "\n")
res <- coloc.susie(S1, S2)
print(res$summary)
