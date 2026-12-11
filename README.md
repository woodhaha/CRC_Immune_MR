# SERPING1 → Colorectal Cancer: East Asian Proteome-wide Mendelian Randomization

Analysis code for:

**"Genetically predicted SERPING1 expression and colorectal cancer risk: the SERPING1 cis-pQTL is confounded by the V480M missense variant"**

## Summary

Two-sample Mendelian randomization integrating East Asian plasma protein QTLs (China Kadoorie Biobank proteome atlas, 7,289 proteins, *n* = 3,965), whole-blood eQTLs (eQTLGen, *n* = 31,684) and BioBank Japan colorectal cancer GWAS (8,305 cases), followed by colocalization, cross-platform adjudication, and clinical + single-cell validation.

The lead finding is that the circulating SERPING1 (C1 inhibitor) signal is an **affinity-proteomics reagent-binding artifact** (lead instrument in complete LD with missense V480M/rs4926; two SomaScan aptamers of opposite sign; mass spectrometry detects no abundance effect), while genetically predicted SERPING1 **expression** (eQTL layer) is associated with increased CRC risk and with the immune-rich MSI-H subtype.

## Data sources (not redistributed here — obtain from the listed repositories)

| Layer | Source | Access |
|-------|--------|--------|
| pQTL (East Asian) | China Kadoorie Biobank plasma proteome atlas (SomaScan 7,289 proteins) | GWAS Catalog `GCST90718748`–`GCST90726343`; CKB PheWeb |
| eQTL (whole blood) | eQTLGen consortium | eqtlgen.org |
| Outcome GWAS | BioBank Japan CRC / gastric cancer | NBDC Human Database `hum0197` (application required) |
| Clinical | TCGA COAD/READ | cBioPortal / GDC |
| External cohorts | GSE39582, GSE14333, GSE71187, GSE143985, GSE192667, GSE71222, GSE159216 | GEO |
| Single-cell | GSE178341, GSE144735 | GEO |
| Proteogenomics | CPTAC-2 COAD | LinkedOmics / CPTAC |
| Cross-platform pQTL | ProteoNexus (Olink) | ProteoNexus database |

## Code layout (`03_Analysis/`)

Scripts are numbered in analysis order:

- `01`–`05` — immune gene set, outcome extraction, Wald-ratio MR, cross-cancer
- `06`–`09` — colocalization prep, sensitivity, eQTL MR
- `10`–`16` — cBioPortal/TCGA clinical, subtypes, meta-MR, ProteoNexus, single-cell
- `17`–`31` — external cohort extraction, CellOracle/GRN, full proteome/transcriptome MR
- `32`–`44` — figure generation (forest, coloc, KM, TME, GRN)
- `45`–`56` — East Asian validation, MS epitope adjudication, CPTAC, GSE71222
- `57`–`64` — adjudication/CPTAC/trans-ancestry/East-Asian replication figures, single-cell clinical
- `65`–`70` — East Asian-only CRC GWAS interrogation (GCST009869) + GSE144735 single-cell replication
- `71`–`75` — display inventory, locus-evidence figure, atlas replication, CRLM cohort
- `99` — deprecated legacy unified figures (guarded; current generators are the numbered scripts above)

Reproduce any estimate by running the corresponding numbered script against the public datasets listed above.

## Note

This repository contains analysis code only. Raw summary statistics and expression matrices are not redistributed; obtain them from the primary repositories above (BioBank Japan data requires an NBDC application/DUA).
