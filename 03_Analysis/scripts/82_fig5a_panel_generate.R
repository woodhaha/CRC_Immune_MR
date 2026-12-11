## Regenerate Fig S7a panel (SERPING1-high vs -low immune microenvironment DE) from
## the canonical archived TCGA COAD/READ GDC STAR-counts RDS (script 09), so the
## figure has a working generating script. Pipeline: Primary Tumor samples only,
## fpkm_uq_unstrand assay, log2(x+1), median SERPING1 split, mean-difference log2FC
## + Mann-Whitney U P. Writes serping1_high_low_panel_regenerated.tsv and compares
## to the legacy archive (which was computed from a now-unarchived TOIL RSEM matrix).
suppressMessages({library(SummarizedExperiment); library(data.table)})
e <- readRDS("03_Analysis/data/tcga_coadread_exp.rds")
cd <- as.data.frame(colData(e))
tp <- which(cd$sample_type == "Primary Tumor")
rd <- as.data.frame(rowData(e)); sy <- rd$gene_name
genes <- c("C1QA","C3","C5","C1R","C1S","CFB","CFH","MASP1","C5AR1","C3AR1",
           "CD274","PDCD1","CTLA4","CD68","MRC1","NOS2","CD8A","CD4","FOXP3","GZMB","PRF1")
cat_zh <- c(rep("补体",10), rep("免疫检查点",3), rep("巨噬细胞",3), rep("T细胞",5))
allg <- c("SERPING1", genes)
ids <- rownames(e)[match(allg, sy)]
stopifnot(!any(is.na(ids)))
a <- assay(e, "fpkm_uq_unstrand")[ids, tp, drop=FALSE]
m <- log2(a + 1)
sp <- m[1, ]; med <- median(sp, na.rm=TRUE)
hi <- sp > med; lo <- sp <= med
cat("n tumor", length(tp), "n high", sum(hi), "n low", sum(lo), "SERPING1 log2 median", round(med,4), "\n")
rows <- list()
for (i in seq_along(genes)) {
  x <- m[i+1, ]; aa <- x[hi]; bb <- x[lo]
  aa <- aa[!is.na(aa)]; bb <- bb[!is.na(bb)]
  lfc <- mean(aa) - mean(bb)
  p <- wilcox.test(aa, bb)$p.value
  rows[[i]] <- data.frame(gene=genes[i], category=cat_zh[i], log2FC=lfc, p=p)
}
out <- do.call(rbind, rows)
fwrite(out, "03_Analysis/data/serping1_high_low_panel_regenerated.tsv", sep="\t")
arch <- fread("03_Analysis/data/serping1_high_low_panel_superseded_toil.tsv")
cmp <- merge(out, arch, by="gene", suffixes=c(".new",".old"))
cmp <- cmp[match(genes, cmp$gene), ]
cat("max |log2FC diff| vs legacy archive:", max(abs(cmp$log2FC.new - cmp$log2FC.old)), "\n")
print(cmp[, .(gene, log2FC.new=round(log2FC.new,3), log2FC.old=round(log2FC.old,3),
              p.new=signif(p.new,3), p.old=signif(p.old,3))])
cat("new: n sig (p<0.05):", sum(out$p<0.05), "of", nrow(out), "; non-sig:", paste(out$gene[out$p>=0.05], collapse=","), "\n")