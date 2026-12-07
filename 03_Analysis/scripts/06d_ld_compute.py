"""Compute 1000G LD matrix for coloc.susie (EAS-only by default).
Input: C:/Users/woodh/Documents/databases/1000G/1000G_chr11.vcf.gz + 1000G_panel.txt (sample->super_pop)
Output: 03_Analysis/data/coloc_ld_clean.bin (float64 n x n) + _positions.txt
"""
import gzip, csv, numpy as np, sys

pop = sys.argv[1] if len(sys.argv) > 1 else "EAS"

# read panel -> sample -> super_pop
eass = set()
with open("C:/Users/woodh/Documents/databases/1000G/1000G_panel.txt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[0] != "sample" and p[2] == pop:
            eass.add(p[0])

pos = [int(r["POS"]) for r in csv.DictReader(open("03_Analysis/data/coloc_serping1.tsv", encoding="utf-8"), delimiter="\t")]
pos_idx = {p: i for i, p in enumerate(pos)}
nvar = len(pos)

# read header -> sample order + EAS mask
samples = []
with gzip.open("C:/Users/woodh/Documents/databases/1000G/1000G_chr11.vcf.gz", "rt") as f:
    for line in f:
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
            break
mask = np.array([s in eass for s in samples], dtype=bool)
print(f"{pop} samples: {mask.sum()} / {len(samples)}")

dosage = np.full((nvar, mask.sum()), np.nan, dtype=np.float32)
with gzip.open("C:/Users/woodh/Documents/databases/1000G/1000G_chr11.vcf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        p = int(c[1])
        if p not in pos_idx: continue
        i = pos_idx[p]
        gi = c[8].split(":").index("GT") if "GT" in c[8] else 0
        k = 0
        for j, s in enumerate(c[9:]):
            if not mask[j]: continue
            a = s.split(":")[gi].replace("|", "/").split("/")
            if len(a) < 2 or "." in a[0] or "." in a[1]:
                k += 1; continue
            dosage[i, k] = (a[0] == "1") + (a[1] == "1")
            k += 1

for i in range(nvar):
    col = dosage[i]; m = np.nanmean(col)
    if np.isnan(m): continue
    col[np.isnan(col)] = m; dosage[i] = col

valid = ~np.isnan(np.nanmean(dosage, axis=1))
centered = dosage[valid] - dosage[valid].mean(axis=1, keepdims=True)
norms = np.sqrt((centered**2).sum(axis=1, keepdims=True)); norms[norms == 0] = 1
R = centered @ centered.T / (norms @ norms.T)
R = np.clip((R + R.T) / 2, -1, 1); np.fill_diagonal(R, 1.0)
pc = np.array(pos)[valid]
R.astype(np.float64).tofile("03_Analysis/data/coloc_ld_clean.bin")
with open("03_Analysis/data/coloc_ld_clean_positions.txt", "w") as f:
    f.write("\n".join(map(str, pc)) + "\n")
print(f"n valid variants: {len(pc)} / {nvar}; offdiag |r|max {np.abs(R-np.eye(len(pc))).max():.3f}")
