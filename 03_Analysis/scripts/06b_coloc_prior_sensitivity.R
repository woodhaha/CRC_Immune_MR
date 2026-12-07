## coloc prior-sensitivity (p12 = 1e-5, 5e-6, 1e-6) + window sensitivity
## Fixes the "prior-sensitive" values (76.0% / 38.8%) previously un-archived.
suppressMessages({library(coloc); library(data.table)})
d <- fread("03_Analysis/data/coloc_serping1.tsv")
lead <- d$POS[which.min(d$p_pqtl)]
mk <- function(ds, p12) {
  snp <- paste(ds$CHR, ds$POS, sep=":")
  d1 <- list(snp=snp, pvalues=ds$p_pqtl, N=3965, MAF=pmin(ds$eaf_pqtl,1-ds$eaf_pqtl), beta=ds$beta_pqtl, varbeta=ds$se_pqtl^2, type="quant")
  d2 <- list(snp=snp, pvalues=ds$p_crc, N=167691, MAF=pmin(ds$eaf_crc,1-ds$eaf_crc), beta=ds$beta_crc, varbeta=ds$se_crc^2, type="cc", s=8305/167691)
  coloc.abf(d1, d2, p12=p12)$summary[c("PP.H3.abf","PP.H4.abf")]
}
cat("=== prior sensitivity (full window) ===\n")
for (p12 in c(1e-5, 5e-6, 1e-6)) {
  r <- mk(d, p12)
  cat(sprintf("p12=%.1e  PP.H3=%.4f  PP.H4=%.4f\n", p12, r["PP.H3.abf"], r["PP.H4.abf"]))
}
cat("=== window sensitivity (default prior) ===\n")
for (w in c(200e3, 500e3, 1000e3)) {
  ds <- d[abs(d$POS - lead) <= w]
  r <- mk(ds, 1e-5)
  cat(sprintf("+-%dkb n=%d  PP.H4=%.4f\n", w/1000, nrow(ds), r["PP.H4.abf"]))
}
