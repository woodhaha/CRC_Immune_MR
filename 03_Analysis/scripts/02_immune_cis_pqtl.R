## Stage 1 — 免疫基因 cis-pQTL 工具变量提取（CKB 东亚图谱）
## 来源：02_Data/pQTL/CKB_pQTL_supplementary_tables.xlsx（ST2 seq→gene, ST3 lead pQTL）
## 输出：03_Analysis/data/immune_cis_pqtl_instruments.tsv
suppressMessages({library(readxl); library(dplyr)})

xlsx <- file.path("02_Data", "pQTL", "CKB_pQTL_supplementary_tables.xlsx")
imm  <- read.table(file.path("03_Analysis", "data", "immune_genes.tsv"),
                   header = TRUE, stringsAsFactors = FALSE)$gene_symbol

## ST2: aptamer(seq) -> Entrez Gene Name（兜底映射）；首行为标题需 skip=1
st2 <- read_excel(xlsx, sheet = "ST2", skip = 1) %>%
  select(Aptamer, `Entrez Gene Name`) %>%
  rename(gene_st2 = `Entrez Gene Name`)

## ST3: lead pQTL (P<5e-09/7596)；首行为标题需 skip=1
st3 <- read_excel(xlsx, sheet = "ST3", skip = 1)

## 只取 cis（蛋白自身基因区，规避反式多效性）
cis <- st3 %>%
  filter(tolower(cis_trans) == "cis") %>%
  left_join(st2, by = "Aptamer") %>%
  mutate(gene = ifelse(is.na(Protein) | Protein == "", gene_st2, Protein))

## 与免疫基因集交集
out <- cis %>% filter(gene %in% imm)

## 工具变量强度 F = (beta/se)^2
out <- out %>% mutate(F = (BETA / SE)^2)

out <- out %>%
  select(Aptamer, gene, SNP, CHR, BP, EA, REF, EA_FREQ, BETA, SE, P, F) %>%
  arrange(gene, CHR, BP)

write.table(out, file.path("03_Analysis", "data", "immune_cis_pqtl_instruments.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

## 基因级去重：每个基因取最强 cis-pQTL（min P），供 Wald-ratio 主分析
## SomaScan 同一基因可有多个 aptamer（如 APOE×4），选信号最强者代表该蛋白
gene_lvl <- out %>%
  group_by(gene) %>%
  slice_min(P, n = 1, with_ties = FALSE) %>%
  ungroup()
write.table(gene_lvl, file.path("03_Analysis", "data", "immune_cis_pqtl_instruments_gene.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("CKB cis-pQTL 总数:", nrow(cis), "\n")
cat("免疫基因 cis-pQTL 工具变量:", nrow(out), "（覆盖", n_distinct(out$gene), "个免疫基因）\n")
cat("基因级去重后:", nrow(gene_lvl), "基因\n")
cat("F<10 的弱 IV:", sum(out$F < 10), "\n")
cat("写出: immune_cis_pqtl_instruments.tsv + _gene.tsv\n")
