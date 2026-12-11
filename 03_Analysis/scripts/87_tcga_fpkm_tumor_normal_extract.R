## Fig 4c REFERENCE RE-EXTRACTION (Round 2 R3M4 honesty fix). This script does NOT
## byte-reproduce the deposited serping1_tumor_normal.tsv: that TSV was produced by the
## TCGAbiolinks GDC session archived in 03_Analysis/logs_tcga.txt (short sample ids with
## _RepNNN suffixes for 13 patients' multiple aliquots; 478 tumour / 41 normal rows).
## This reference pipeline writes a DIFFERENT schema (full barcodes, sample_type, patient)
## to a separate file so re-running can never overwrite the deposited record.
## 74_ derives the patient-level analysis table (aliquot mean, 456 patients) from the
## deposited TSV. TCGA-COAD only (no READ). Requires GDC access + TCGAbiolinks 2.40.0.
suppressMessages({library(TCGAbiolinks); library(SummarizedExperiment)})
query <- GDCquery(project = "TCGA-COAD",
                  data.category = "Transcriptome Profiling",
                  data.type = "Gene Expression Quantification",
                  workflow.type = "HTSeq - FPKM",
                  sample.type = c("Primary Tumor", "Solid Tissue Normal"))
GDCdownload(query, method = "api", files.per.chunk = 50)
se <- GDCprepare(query)
fpkm <- assay(se, "fpkm")
gene <- rowData(se)$gene_name
sp <- fpkm[gene == "SERPING1", , drop = FALSE]
cd <- as.data.frame(colData(se))
out <- data.frame(sample = colnames(sp),
                  SERPING1 = as.numeric(colMeans(sp)),  # aggregate multiple SERPING1 rows by gene_name
                  sample_type = cd$sample_type,
                  patient = substr(cd$barcode, 1, 12))
write.table(out, "03_Analysis/data/serping1_tumor_normal_reextract_reference.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
cat("tumour", sum(cd$sample_type == "Primary Tumor"), "normal", sum(cd$sample_type == "Solid Tissue Normal"), "\n")