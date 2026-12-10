## Does trimming the eQTL SNP set by p-value change PP.H4?
## Empirical check for the MAEEA/CBEA "significant-only" browser-table problem:
## coloc enumerates configurations over the supplied n SNPs, so shrinking n
## changes the H3/H4 prior balance (Wallace 2020, PLoS Genet 10.1371/journal.pgen.1008720).
## Data: JCTF 2024 (n=1019) full-nominal SERPING1 cis-eQTL x BBJ CRC, same input as 80_jctf2024_coloc.R
suppressMessages({library(coloc); library(data.table)})
d <- fread("03_Analysis/data/jctf2024_crc_coloc_matched.tsv")

mk <- function(sub) list(
  d1 = list(snp=sub$snp, pvalues=sub$jP, N=1019, MAF=sub$jmaf, beta=sub$jbeta,
            varbeta=sub$jse^2, type="quant"),
  d2 = list(snp=sub$snp, pvalues=sub$cP, N=167691, MAF=sub$cmaf, beta=sub$cbeta,
            varbeta=sub$cse^2, type="cc", s=8305/167691))

run <- function(label, sub, p12=NULL) {
  if (nrow(sub) < 10) { cat(sprintf("%-34s n=%4d  SKIPPED (<10 SNPs)\n", label, nrow(sub))); return(invisible()) }
  D <- mk(sub); D1 <- D$d1; D2 <- D$d2
  r <- if (is.null(p12)) coloc.abf(D1, D2) else coloc.abf(D1, D2, p12=p12)
  s <- as.numeric(r$summary[c("PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")])
  cat(sprintf("%-34s n=%4d  H0=%.3f H1=%.3f H2=%.3f H3=%.3f PP.H4=%.4f\n",
              label, nrow(sub), s[1], s[2], s[3], s[4], s[5]))
  invisible(s)
}

cat("=== eQTL-side truncation (rank by eQTL p, keep top k) ===\n")
ds <- d[order(jP)]
run("all nominal variants (baseline)", ds)
for (thr in c(1e-3, 1e-4, 1e-5, 5e-6, 1e-6)) run(sprintf("eQTL p < %g", thr), ds[jP < thr])
for (k in c(200, 100, 50, 20, 10, 5, 3, 1)) run(sprintf("top %d eQTL variants", k), head(ds, k))

cat("\n=== same truncations at conservative p12 = 1e-6 ===\n")
run("all nominal variants (baseline)", ds, p12=1e-6)
run("top 20 eQTL variants", head(ds,20), p12=1e-6)
run("top 5 eQTL variants", head(ds,5), p12=1e-6)

cat("\n=== CRC-side truncation (the mirror-image problem) ===\n")
dc <- d[order(cP)]
for (thr in c(1e-3, 5e-4, 2e-4, 1e-4)) run(sprintf("CRC p < %g", thr), d[cP < thr])

cat("\n=== SMR top-SNP test is the Wald ratio, arithmetically ===\n")
t1 <- ds[1]
cat(sprintf("top eQTL variant %s: b_eQTL=%.4f se=%.4f p=%.3g | b_CRC=%.4f se=%.4f p=%.3g\n",
            t1$rsid, t1$jbeta, t1$jse, t1$jP, t1$cbeta, t1$cse, t1$cP))
wr <- t1$cbeta / t1$jbeta
se <- sqrt((t1$cse/t1$jbeta)^2 + (t1$cbeta*t1$jse/t1$jbeta^2)^2)
cat(sprintf("Wald log-OR=%.4f se=%.4f OR=%.3f (95%% %.3f-%.3f) p=%.3g\n",
            wr, se, exp(wr), exp(wr-1.96*se), exp(wr+1.96*se),
            2*pnorm(-abs(wr/se))))
