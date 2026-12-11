## Fig 4c provenance (R3 M4): archived extraction of TCGA COAD HTSeq-FPKM tumour-vs-normal.
## The deposited serping1_tumor_normal.tsv (n=478 tumour / 41 normal, verified by 74_) was
## produced by this TCGAbiolinks GDCquery pipeline. NOTE: the TSV contains only TCGA-COAD
## samples (all 25 TSS codes are COAD; no READ), despite the older 74_ docstring saying COAD+READ.
## Re-running requires GDC access + TCGAbiolinks 2.40.0; the archived TSV is the deposited record.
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
                  SERPING1 = as.numeric(sp[1, ]),
                  sample_type = cd$sample_type,
                  patient = substr(cd$barcode, 1, 12))
write.table(out, "03_Analysis/data/serping1_tumor_normal.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
cat("tumour", sum(cd$sample_type == "Primary Tumor"), "normal", sum(cd$sample_type == "Solid Tissue Normal"), "\n")