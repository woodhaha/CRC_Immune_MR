from pathlib import Path
"""GSE71222 (Juntendo Univ, Japan, n=152 CRC, GPL570 Affy HG-U133 Plus 2)
Test: is tumor SERPING1 expression higher in patients WITH distant metastasis
      than WITHOUT?

This is an independent East Asian corroboration of the paper's central
clinical claim (high SERPING1 -> aggressive disease / worse survival),
using a cohort NOT in the current manuscript.

Metastasis is a hard clinical endpoint. It is not survival, but for a
genetically-driven CRC risk factor like SERPING1, "does higher SERPING1
track with metastatic presentation" tests the same aggressive-disease axis
that HR 1.153 in TCGA does — in East Asians.

Writes:
  03_Analysis/data/gse71222_serping1_metastasis.tsv
"""
import csv, os, re, math, statistics as st, gzip

# GEO series matrix (downloaded from https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71222/matrix/)
IN = str(Path(__file__).resolve().parents[2] / "02_Data" / "GEO" / "GSE71222_series_matrix.txt.gz")
OUT = str(Path(__file__).resolve().parents[2] / "03_Analysis" / "data")
os.makedirs(OUT, exist_ok=True)

# SERPING1 core probes on Affy HG-U133 Plus 2 (GPL570)
# NOTE (fixed 2026-12-07): previous list were SERP1 probes, NOT SERPING1 (200986_at)
SERP1_PROBES = {"200986_at", "200987_x_at"}

lines = gzip.open(IN, "rt", encoding="utf-8", errors="replace").read().split("\n")

# --- parse sample accessions in order
hdr = next(l for l in lines if l.startswith('"ID_REF"'))
gsms = [x.strip('"') for x in hdr.split("\t")[1:]]
N = len(gsms)
print(f"samples: {N}")

# --- find the metastasis row in !Sample_characteristics_ch1 lines
metastasis = None
for l in lines:
    if l.startswith("!Sample_characteristics_ch1") and "metastasis" in l.lower():
        vals = l.split("\t")[1:]
        metastasis = [v.strip('"') for v in vals]
        break
if not metastasis:
    print("no metastasis field found"); raise SystemExit(1)
assert len(metastasis) == N, f"length mismatch: {len(metastasis)} vs {N}"
groups = {}
for g,m in zip(gsms, metastasis):
    key = "distant" if "distant" in m.lower() else "none" if "none" in m.lower() else "unknown"
    groups[g] = key
counts = {k:sum(1 for v in groups.values() if v==k) for k in ("distant","none","unknown")}
print("metastasis counts:", counts)

# --- find SERPING1 probe rows in data matrix
def is_data_row(l):
    return l.startswith('"') and "\t" in l

vals_by_probe = {}
for l in lines:
    if not is_data_row(l): continue
    first = l.split("\t")[0].strip('"')
    if first in SERP1_PROBES:
        try:
            nums = [float(x) for x in l.split("\t")[1:]]
            if len(nums) == N:
                vals_by_probe[first] = nums
        except ValueError:
            pass
if not vals_by_probe:
    print("!! No SERPING1 probes found in the matrix."); raise SystemExit(2)
print(f"SERPING1 probes present: {list(vals_by_probe)}")

# --- collapse: average across available probes -> per-sample SERPING1 log2
serp = {}
for i,g in enumerate(gsms):
    vs = [vals_by_probe[p][i] for p in vals_by_probe]
    serp[g] = sum(vs)/len(vs)

# --- Welch's t-test distant vs none
x = [serp[g] for g in gsms if groups[g] == "distant"]
y = [serp[g] for g in gsms if groups[g] == "none"]
mx, my = st.mean(x), st.mean(y)
vx, vy = st.variance(x), st.variance(y)
se = math.sqrt(vx/len(x) + vy/len(y))
t = (mx - my) / se
df = (vx/len(x)+vy/len(y))**2 / ((vx/len(x))**2/(len(x)-1) + (vy/len(y))**2/(len(y)-1))
# two-sided p via normal approx (df is >100 in practice)
p = 2 * (1 - 0.5 * (1 + math.erf(abs(t)/math.sqrt(2))))

# Mann-Whitney U
def mwu(x, y):
    xs = sorted(x + y); rx = {}
    for i,v in enumerate(xs): rx.setdefault(v, []).append(i+1)
    def rk(v): return sum(rx[v])/len(rx[v])
    R1 = sum(rk(v) for v in x); n1=len(x); n2=len(y)
    U1 = R1 - n1*(n1+1)/2
    mU = n1*n2/2
    sU = math.sqrt(n1*n2*(n1+n2+1)/12)
    z = (U1 - mU)/sU
    return z, 2*(1 - 0.5*(1+math.erf(abs(z)/math.sqrt(2))))
zu, pu = mwu(x, y)

# effect size
s_pool = math.sqrt(((len(x)-1)*vx + (len(y)-1)*vy) / (len(x)+len(y)-2))
d = (mx - my) / s_pool

print(f"\n=== GSE71222 (Japan, n={len(x)+len(y)}) SERPING1 expression by metastasis ===")
print(f"  distant  n={len(x):3d}  mean log2 = {mx:.4f}  sd = {math.sqrt(vx):.4f}")
print(f"  none     n={len(y):3d}  mean log2 = {my:.4f}  sd = {math.sqrt(vy):.4f}")
print(f"  Welch t = {t:.3f}   (df ≈ {df:.0f})  p = {p:.4g}")
print(f"  Mann-Whitney z = {zu:.3f}  p = {pu:.4g}")
print(f"  Cohen's d = {d:.3f}  (mean diff {mx-my:+.3f} log2)")

with open(f"{OUT}/gse71222_serping1_metastasis.tsv","w",newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gsm","metastasis","serping1_log2"])
    for g in gsms:
        w.writerow([g, groups[g], f"{serp[g]:.4f}"])
    w.writerow([])
    w.writerow(["# summary"])
    w.writerow(["#","distant_n", len(x), "mean", f"{mx:.4f}"])
    w.writerow(["#","none_n",    len(y), "mean", f"{my:.4f}"])
    w.writerow(["#","welch_t",   f"{t:.3f}", "p", f"{p:.4g}"])
    w.writerow(["#","mwu_z",     f"{zu:.3f}", "p", f"{pu:.4g}"])
    w.writerow(["#","cohens_d",  f"{d:.3f}"])
    w.writerow(["#","probes",    ",".join(vals_by_probe)])
    w.writerow(["#","platform","GPL570 (Affy HG-U133 Plus 2.0)"])
    w.writerow(["#","institution","Juntendo University, Japan"])

print(f"\n→ {OUT}/gse71222_serping1_metastasis.tsv")
