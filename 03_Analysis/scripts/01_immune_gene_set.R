## Stage 1 — 免疫基因集提取
## MSigDB 2026.1 已无裸 GOBP_IMMUNE_RESPONSE（GO:0006955），取全部 GOBP_*IMMUNE_RESPONSE* 子集并集
## 输出：03_Analysis/data/immune_genes.tsv
suppressMessages({library(msigdbr); library(dplyr)})

d <- msigdbr(species = "Homo sapiens")

imm <- d %>%
  filter(gs_subcollection == "GO:BP" & grepl("IMMUNE_RESPONSE", gs_name)) %>%
  select(gene_symbol) %>%
  distinct() %>%
  arrange(gene_symbol)

out <- file.path("03_Analysis", "data", "immune_genes.tsv")
write.table(imm, out, sep = "\t", row.names = FALSE, quote = FALSE)
cat("免疫基因集（GOBP_*IMMUNE_RESPONSE* 并集）:", nrow(imm), "基因\n")
cat("写出:", out, "\n")
