"""Compute 1000G LD matrix for coloc.susie (single-pass, valid-variant subset).
Input: 02_Data/GWAS/1000G_chr11.vcf.gz (download from
  ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
  ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz)
Output: 03_Analysis/data/coloc_ld_clean.bin (float64, n x n) + _positions.txt
All 2504 samples (multi-ethnic); EAS-only LD would need the sample panel.
"""
import gzip, csv, numpy as np

pos = [int(r["POS"]) for r in csv.DictReader(open("03_Analysis/data/coloc_serping1.tsv", encoding="utf-8"), delimiter="\t")]
pos_idx = {p: i for i, p in enumerate(pos)}
nvar = len(pos)

ns = 0
with gzip.open("02_Data/GWAS/1000G_chr11.vcf.gz", "rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            ns = len(line.rstrip("\n").split("\t")) - 9
            break

dosage = np.full((nvar, ns), np.nan, dtype=np.float32)
with gzip.open("02_Data/GWAS/1000G_chr11.vcf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        p = int(c[1])
        if p not in pos_idx: continue
        i = pos_idx[p]
        gi = c[8].split(":").index("GT") if "GT" in c[8] else 0
        for j, s in enumerate(c[9:]):
            a = s.split(":")[gi].replace("|", "/").split("/")
            if len(a) < 2 or "." in a[0] or "." in a[1]: continue
            dosage[i, j] = (a[0] == "1") + (a[1] == "1")

for i in range(nvar):
    col = dosage[i]; m = np.nanmean(col)
    if np.isnan(m): continue
    col[np.isnan(col)] = m; dosage[i] = col

valid = ~np.isnan(np.diag(dosage @ dosage.T))  # marker: all-NaN rows give NaN
valid = ~np.isnan(np.nanmean(dosage, axis=1))
centered = dosage[valid] - dosage[valid].mean(axis=1, keepdims=True)
norms = np.sqrt((centered**2).sum(axis=1, keepdims=True)); norms[norms == 0] = 1
R = centered @ centered.T / (norms @ norms.T)
R = np.clip((R + R.T) / 2, -1, 1); np.fill_diagonal(R, 1.0)
pc = np.array(pos)[valid]
R.astype(np.float64).tofile("03_Analysis/data/coloc_ld_clean.bin")
with open("03_Analysis/data/coloc_ld_clean_positions.txt", "w") as f:
    f.write("\n".join(map(str, pc)) + "\n")
print(f"n variants: {len(pc)} (valid) / {nvar}; LD saved {R.shape}; offdiag |r|max {np.abs(R-np.eye(len(pc))).max():.3f}")
