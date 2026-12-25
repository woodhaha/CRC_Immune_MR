# SERPING1 → Colorectal Cancer: Mendelian Randomization & Cis-pQTL Epitope Adjudication

Analysis code for:

**"Protein-Altering Variant Epitope Artifacts in East Asian Plasma Proteome Mendelian Randomization of Colorectal Cancer: Mass-Spectrometry and SERPING1 V480M Adjudication"**

## Summary

Two-sample Mendelian randomization integrating East Asian plasma protein QTLs (China Kadoorie Biobank proteome atlas, 7,289 proteins, *n* = 3,965), whole-blood eQTLs (eQTLGen, *n* = 31,684) and BioBank Japan colorectal cancer GWAS (8,305 cases), followed by colocalization, cross-platform adjudication, and clinical + single-cell validation.

The lead finding is that across **1,069 deduplicated East Asian SomaScan cis-pQTLs (931 unique proteins)**, **23.9% (256/1,069)** are direct same-gene canonical coding PAVs — including **47 East-Asian-specific PAV aptamers (42 proteins; $\mathrm{MAF}_{\mathrm{EUR}} < 1\%$)** rare or absent in European LC-MS reference atlases — significantly enriched for exact-variant mass-spectrometry epitope flags (OR = 3.83, *P* = 0.041) and symmetric direct-lead multi-aptamer sign flips (63.6% vs 25.3%, OR = 5.18, *P* = 9.06×10⁻⁴). At **SERPING1 (C1 inhibitor)**, the circulating plasma-protein signal is an **affinity-proteomics reagent-binding artifact** at buried $\beta$-strand s4B V480M (rs4926; two SomaScan aptamers of opposite sign; Olink reverses; mass spectrometry detects no abundance shift), while whole-blood **expression** (eQTL layer) shows only a nominal BioBank Japan association (BH-FDR = 0.139; blood-restricted in GTEx v10, null in pure Europeans, unconfirmed in larger East Asian CRC GWAS), and measured tumor SERPING1 expression is elevated in the immune-rich MSI-H subtype; the mediating molecular species and causality remain unresolved.

## Data sources (not redistributed here — obtain from the listed repositories)

| Layer | Source | Access |
|-------|--------|--------|
| pQTL (East Asian) | China Kadoorie Biobank plasma proteome atlas (SomaScan 7,289 proteins) | GWAS Catalog `GCST90718748`–`GCST90726343`; CKB PheWeb |
| eQTL (whole blood & multi-tissue) | eQTLGen (*n* = 31,684); MAEEA (*n* = 2,024 = CBEA 1,005 + JCTF 1,019); JCTF (NBDC `hum0343.v3`/`v2`); GTEx v10 | eqtlgen.org; biosino.org/maeea; NBDC; gtexportal.org |
| Outcome GWAS | BioBank Japan CRC / gastric cancer & BBJ+UKB+FinnGen meta-GWAS; trans-ancestry (`GCST90129505`) & European-only (`GCST90255675`); East Asian-only (`GCST009869`) | NBDC Human Database `hum0197` (application required); GWAS Catalog |
| LD & structure | 1000 Genomes phase 3 EAS; ToMMo 61KJPN (jMorp); active & latent human C1-INH crystal structures (`PDB 5DU3`, `2OAY`) | IGSR; jmorp.megabank.tohoku.ac.jp; RCSB PDB |
| Clinical | TCGA COAD/READ | cBioPortal / GDC |
| External cohorts | GSE39582, GSE14333, GSE71187, GSE143985, GSE192667, GSE71222, GSE159216, GSE21510, GSE6988, GSE28702, GSE17536, GSE41258 | GEO |
| Single-cell | GSE178341, GSE144735 | GEO |
| Proteogenomics | CPTAC-2 COAD | LinkedOmics / CPTAC |
| Cross-platform & MS adjudication | ProteoNexus (Olink); Suhre et al. (*Nat Genet* 2025, ST7/ST9 MSPA peptide scores); Ensembl VEP GRCh38 | ProteoNexus database; doi:10.1038/s41588-025-02413-w; rest.ensembl.org |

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
- `90` — proteome-wide gene-level mass-spectrometry (Suhre 2025 ST9) epitope audit and per-allele `rs4926` power & upper-bound checks (`90_proteome_epitope_audit_and_power.py`)
- `91` — vector Main Figure 1 study-design diagram generator (`91_fig1_study_design.py`)
- `92` — canonical-transcript Ensembl VEP coding PAV audit across 1,069 CKB aptamers (931 proteins), ALT-matched 1000G EAS/EUR MAFs, exact-rsID MSPA, and symmetric multi-aptamer concordance (`92_variant_level_pav_and_multiaptamer_audit.py`)
- `93` — PDB 5DU3 vs 2OAY structural superposition, Shrake–Rupley SASA/rASA, and $\beta$-strand s4B heavy-atom contact mapping (`93_serping1_v480m_structural_and_peptide_map.py`)
- `94` — depth-normalized $\ln(1 + \mathrm{CP10k})$ patient-level single-cell pseudo-bulk (4-compartment BH-FDR) and multivariable Cox PH / piecewise / 60-month RMST diagnostics (`94_scrna_cp10k_pseudobulk_and_cox_ph_upgrade.py`)
- `95`–`99` — ACS-width figure generators (`95`–`98`) and 8-cohort primary-CRC distant-metastasis harmonization (`99_export_crc_metastasis_cohorts.py`)

Reproduce any estimate by running the corresponding numbered script against the public datasets listed above (reference Python and R environments are archived in `requirements.txt` and `R_environment.txt`).

## Note

This repository contains analysis code only. Raw summary statistics and expression matrices are not redistributed; obtain them from the primary repositories above (BioBank Japan data requires an NBDC application/DUA).
