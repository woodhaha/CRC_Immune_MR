suppressMessages(library(SummarizedExperiment))
e <- readRDS("03_Analysis/data/tcga_coadread_exp.rds")
rd <- as.data.frame(rowData(e)); sy <- rd$gene_name
cat("=== SERPING1 rows ===\n"); print(rd[sy=="SERPING1", , drop=FALSE])
cat("=== C1QA rows ===\n"); print(rd[sy=="C1QA", , drop=FALSE])
cat("=== ENSG00000079435 (canonical SERPING1) label ===\n")
ix <- grep("^ENSG00000079435", rownames(e)); print(rd[ix, , drop=FALSE])
cd <- as.data.frame(colData(e))
cat("=== sample_type ===\n"); print(table(cd$sample_type))
cat("=== shortLetterCode ===\n"); print(table(cd$shortLetterCode))
# tumor-only subset
tp <- which(cd$sample_type=="Primary Tumor")
cat("n primary tumor:", length(tp), "\n")
genes <- c("SERPING1","C1QA","C3","NOS2","MRC1","CD274")
ids <- rownames(e)[match(genes, sy)]
for (an in c("fpkm_uq_unstrand","fpkm_unstrand","tpm_unstrand")) {
  a <- assay(e, an)[ids, tp, drop=FALSE]
  m <- log2(a+1)
  sp <- m[1,]; med <- median(sp, na.rm=TRUE); hi <- sp>med; lo <- sp<=med
  lfc <- sapply(2:6, function(j){x<-m[j,];mean(x[hi],na.rm=TRUE)-mean(x[lo],na.rm=TRUE)})
  cat(an,"tumor-only log2(x+1) nHi",sum(hi),"C1QA",round(lfc[1],4),"C3",round(lfc[2],4),"NOS2",round(lfc[3],4),"MRC1",round(lfc[4],4),"CD274",round(lfc[5],4),"\n")
}
cat("ARCHIVE: C1QA 1.3986 C3 2.1436 NOS2 -0.4366 MRC1 1.7504 CD274 1.1065\n")