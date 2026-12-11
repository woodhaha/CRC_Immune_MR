## TGR5(GPBAR1) eQTLGen x BBJ_META CC coloc.abf — 祖辈匹配(EUR主导) + MR显著结局
## 对照: 27/06 只在 BBJ EAS 做过 (PP.H4=0.025, 病轴 z~1.5 无力); META 病轴 z~3.2
suppressMessages({library(coloc); library(data.table)})

d <- fread("F:/Researching/CRC_Microbiota/03_Analysis/host_axis/coloc_input_meta.tsv")
cat("SNP 数:", nrow(d), "\n")

d1 <- list(snp = d$snp, pvalues = 2*pnorm(-abs(d$eqtl_beta/d$eqtl_se)),
           N = 31684, MAF = d$eqtl_maf,
           beta = d$eqtl_beta, varbeta = d$eqtl_se^2, type = "quant")
mk_d2 <- function(ncase, nctrl) list(snp = d$snp, pvalues = 2*pnorm(-abs(d$gwas_beta/d$gwas_se)),
           N = ncase + nctrl, MAF = d$gwas_maf,
           beta = d$gwas_beta, varbeta = d$gwas_se^2, type = "cc", s = ncase/(ncase+nctrl))

res <- coloc.abf(d1, mk_d2(14886, 158177))
cat("=== TGR5 eQTLGen x BBJ_META coloc.abf ===\n")
print(res$summary)
cat("\n--- p12 敏感性 ---\n")
for (p12 in c(1e-6, 5e-6)) {
  cat(sprintf("p12=%.0e: ", p12))
  print(coloc.abf(d1, mk_d2(14886, 158177), p12=p12)$summary[c("PP.H3.abf","PP.H4.abf")])
}
cat("\n--- N/s 敏感性 (beta+varbeta 给定时对照数控是否影响结果) ---\n")
for (nctrl in c(158177, 400000, 600000)) {
  s <- coloc.abf(d1, mk_d2(14886, nctrl))$summary
  cat(sprintf("nctrl=%d: PP.H3=%.4f PP.H4=%.4f\n", nctrl, s["PP.H3.abf"], s["PP.H4.abf"]))
}
cat("\n--- 顶 SNP (按 eQTL |Z|) ---\n")
d[, z := abs(eqtl_beta/eqtl_se)]
print(d[order(-z)][1:5, .(snp, pos, eqtl_beta, eqtl_se, gwas_beta, gwas_se)])
write.csv(data.frame(term = names(res$summary), value = as.numeric(res$summary)),
          "F:/Researching/CRC_Microbiota/03_Analysis/host_axis/coloc_meta_summary.tsv", row.names = FALSE)
