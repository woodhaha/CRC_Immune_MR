# SERPING1 → Colorectal Cancer: Mendelian Randomization & Cis-pQTL Epitope Adjudication

Analysis code for:

**"Epitope-binding artifacts in East Asian proteome-wide Mendelian randomization of colorectal cancer: a proteome-wide audit and SERPING1 V480M case study"**

## Summary

Two-sample Mendelian randomization integrating East Asian plasma protein QTLs (China Kadoorie Biobank proteome atlas, 7,289 proteins, *n* = 3,965), whole-blood eQTLs (eQTLGen, *n* = 31,684) and BioBank Japan colorectal cancer GWAS (8,305 cases), followed by colocalization, cross-platform adjudication, and clinical + single-cell validation.

The lead finding is that the circulating SERPING1 (C1 inhibitor) signal is an **affinity-proteomics reagent-binding artifact** (lead instrument in complete LD with missense V480M/rs4926; two SomaScan aptamers of opposite sign; mass spectrometry detects no abundance effect), while genetically predicted SERPING1 **expression** (eQTL layer) is nominally associated with increased East Asian CRC risk (not passing FDR, and attenuated/non-significant in larger East Asian–only GWAS interrogation and pure European CRC), and measured tumour SERPING1 expression is elevated in the immune-rich MSI-H subtype; the mediating molecular species and causality remain unresolved.

## Data sources (not redistributed here — obtain from the listed repositories)

| Layer | Source | Access |
|-------|--------|--------|
| pQTL (East Asian) | China Kadoorie Biobank plasma proteome atlas (SomaScan 7,289 proteins) | GWAS Catalog `GCST90718748`–`GCST90726343`; CKB PheWeb |
| eQTL (whole blood & multi-tissue) | eQTLGen (*n* = 31,684); MAEEA (*n* = 2,024 = CBEA 1,005 + JCTF 1,019); JCTF (NBDC `hum0343.v3`/`v2`); GTEx v10 | eqtlgen.org; biosino.org/maeea; NBDC; gtexportal.org |
| Outcome GWAS | BioBank Japan CRC / gastric cancer & BBJ+UKB+FinnGen meta-GWAS; trans-ancestry (`GCST90129505`) & European-only (`GCST90255675`); East Asian-only (`GCST009869`) | NBDC Human Database `hum0197` (application required); GWAS Catalog |
| LD & structure | 1000 Genomes phase 3 EAS; ToMMo 61KJPN (jMorp); active human C1-INH crystal structure (`PDB 5DU3`) | IGSR; jmorp.megabank.tohoku.ac.jp; RCSB PDB |
| Clinical | TCGA COAD/READ | cBioPortal / GDC |
| External cohorts | GSE39582, GSE14333, GSE71187, GSE143985, GSE192667, GSE71222, GSE159216 | GEO |
| Single-cell | GSE178341, GSE144735 | GEO |
| Proteogenomics | CPTAC-2 COAD | LinkedOmics / CPTAC |
| Cross-platform & MS adjudication | ProteoNexus (Olink); Suhre et al. (*Nat Genet* 2025, ST9 MSPA peptide scores) | ProteoNexus database; doi:10.1038/s41588-025-02413-w |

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
- `76`–`88` — ancestry-matched East Asian eQTL MR (MAEEA/CBEA), JCTF 2022/2024 colocalization, SMR/HEIDI (`smr_omics_locus_plot_serping1.py`, `smr_omics_plot_serping1.py`, `fig_smr_effect_serping1.py`), contiguous-window empirical nulls, clinical & reviewer-round reanalyses
- `89` — pure European CRC (`GCST90255675`), exact IVW-deconvolved signed East Asian–only CRC, GTEx v10 multi-tissue eQTL, and V480M structural/VEP annotation (`89_eur_deconvolved_eas_and_gtex.py`)
- `90` — proteome-wide gene-level mass-spectrometry (Suhre 2025 ST9) epitope audit across all 916 CKB proteins, distinct multi-aptamer sign-discordance check, and per-allele `rs4926` power & 95% equivalence bounds (`90_proteome_epitope_audit_and_power.py`)
- `91` — vector Main Figure 1 study-design diagram generator (`91_fig1_study_design_eje.py`)
- `99` — deprecated legacy unified figures (guarded; current generators are the numbered scripts above)

Reproduce any estimate by running the corresponding numbered script against the public datasets listed above (reference Python and R environments are archived in `requirements.txt` and `R_environment.txt`).

## Note

This repository contains analysis code only. Raw summary statistics and expression matrices are not redistributed; obtain them from the primary repositories above (BioBank Japan data requires an NBDC application/DUA).
