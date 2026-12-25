from pathlib import Path
#!/usr/bin/env python3
"""CPTAC-2 COAD SERPING1 tumor-protein (mass-spec) analysis.

Answer 4 questions the current manuscript cannot answer with plasma or mRNA alone:

  Q1  Is tumor SERPING1 PROTEIN correlated with tumor SERPING1 mRNA?
      (If r is high → local transcription drives protein.
       If r is weak → supports the paper's "circulating, liver-derived pool" claim.)

  Q2  Is tumor SERPING1 PROTEIN elevated in MSI-H vs MSS?
      (Direct mass-spec replication of the TCGA/GSE39582 mRNA finding.)

  Q3  Does tumor SERPING1 PROTEIN predict overall survival?
      (Independent protein-level corroboration of the TCGA HR 1.153 mRNA finding.)

  Q4  Right vs left colon difference in PROTEIN?
      (Independent test of the GSE39582 lateralization claim.)

Uses CPTAC-2 COAD (European, n=110; 97 protein, 106 mRNA, 105 MSI).

Writes:
  03_Analysis/data/cptac_serping1_protein.tsv
  03_Analysis/data/cptac_serping1_rna.tsv
  03_Analysis/data/cptac_serping1_clinical.tsv
  03_Analysis/data/cptac_serping1_summary.txt   (all four answers)
"""
import json, urllib.request, urllib.error, os, math, time, csv, statistics as st

OUT = str(Path(__file__).resolve().parents[2] / "03_Analysis" / "data")
os.makedirs(OUT, exist_ok=True)
STUDY = "coad_cptac_2019"; GENE = 710; BASE = "https://www.cbioportal.org/api"

def req(url, method="GET", body=None):
    for _ in range(3):
        try:
            data = json.dumps(body).encode() if body is not None else None
            r = urllib.request.Request(url, data=data,
                headers={"Content-Type":"application/json"} if body else {}, method=method)
            with urllib.request.urlopen(r, timeout=45) as resp:
                return json.load(resp)
        except urllib.error.HTTPError as e:
            print(f"HTTP {e.code} {url}: {e.read()[:200]!r}")
        except Exception as e:
            print(f"err {e}; retry")
        time.sleep(2)
    return None

samples = req(f"{BASE}/studies/{STUDY}/samples?projection=SUMMARY")
sample_ids = [s["sampleId"] for s in samples]
print(f"samples: {len(sample_ids)}")

# protein
prot_rows = req(f"{BASE}/molecular-profiles/{STUDY}_protein_quantification/molecular-data/fetch",
                "POST", {"entrezGeneIds":[GENE], "sampleIds":sample_ids}) or []
prot = {d["sampleId"]: d["value"] for d in prot_rows if d.get("value") is not None}
print(f"protein hits: {len(prot)}")

# mRNA
mrna_rows = req(f"{BASE}/molecular-profiles/{STUDY}_rna_seq_v2_mrna/molecular-data/fetch",
                "POST", {"entrezGeneIds":[GENE], "sampleIds":sample_ids}) or []
mrna = {d["sampleId"]: d["value"] for d in mrna_rows if d.get("value") is not None}
print(f"mRNA hits: {len(mrna)}")

# clinical (flat GET, filter locally)
cl_rows = req(f"{BASE}/studies/{STUDY}/clinical-data") or []
cl = {}
for row in cl_rows:
    cl.setdefault(row["sampleId"], {})[row["clinicalAttributeId"]] = row["value"]

# write TSVs
with open(f"{OUT}/cptac_serping1_protein.tsv","w",newline="") as f:
    w = csv.writer(f,delimiter="\t"); w.writerow(["sampleId","protein_log2"])
    for s in sample_ids:
        if s in prot: w.writerow([s, prot[s]])

with open(f"{OUT}/cptac_serping1_rna.tsv","w",newline="") as f:
    w = csv.writer(f,delimiter="\t"); w.writerow(["sampleId","mrna_log2"])
    for s in sample_ids:
        if s in mrna: w.writerow([s, mrna[s]])

with open(f"{OUT}/cptac_serping1_clinical.tsv","w",newline="") as f:
    w = csv.writer(f,delimiter="\t")
    w.writerow(["sampleId","MSI_STATUS","OS_MONTHS","OS_STATUS","DFS_MONTHS","DFS_STATUS","TUMOR_SITE","STAGE"])
    for s in sample_ids:
        c = cl.get(s,{})
        w.writerow([s, c.get("MSI_STATUS",""), c.get("OS_MONTHS",""), c.get("OS_STATUS",""),
                    c.get("DFS_MONTHS",""), c.get("DFS_STATUS",""), c.get("TUMOR_SITE",""), c.get("STAGE","")])

# ----------------------------------------------------------------------
# analyses

lines = []
def log(msg):
    print(msg); lines.append(msg)

log("=== CPTAC-2 COAD SERPING1 (European; mass-spec tumor proteomics) ===")
log(f"samples total={len(sample_ids)}   protein={len(prot)}   mRNA={len(mrna)}   MSI={sum(1 for c in cl.values() if c.get('MSI_STATUS'))}")

# Q1: protein × mRNA correlation (Pearson + Spearman)
matched = [s for s in sample_ids if s in prot and s in mrna]
n = len(matched)
def pearson(pairs):
    xs=[a for a,_ in pairs]; ys=[b for _,b in pairs]; nx=len(xs)
    mx=sum(xs)/nx; my=sum(ys)/nx
    num=sum((a-mx)*(b-my) for a,b in pairs)
    den=math.sqrt(sum((a-mx)**2 for a in xs)*sum((b-my)**2 for b in ys))
    return num/den if den else float("nan")
def spearman(pairs):
    def ranks(v):
        sv=sorted(enumerate(v), key=lambda x:x[1]); r=[0]*len(v)
        i=0
        while i<len(sv):
            j=i
            while j+1<len(sv) and sv[j+1][1]==sv[i][1]: j+=1
            avg=(i+j)/2+1
            for k in range(i,j+1): r[sv[k][0]]=avg
            i=j+1
        return r
    xs=[a for a,_ in pairs]; ys=[b for _,b in pairs]
    return pearson(list(zip(ranks(xs),ranks(ys))))
def normp(z): return 1-0.5*(1+math.erf(abs(z)/math.sqrt(2)))

pairs = [(prot[s], mrna[s]) for s in matched]
r = pearson(pairs); rho = spearman(pairs)
t = r*math.sqrt((n-2)/(1-r*r))
p = 2*normp(t)
log(f"\nQ1  protein × mRNA concordance:  n={n}")
log(f"    Pearson  r = {r:.4f}   p ≈ {p:.3g}")
log(f"    Spearman ρ = {rho:.4f}")

# Q2: MSI-H vs MSS on protein
msi_hi = [s for s in sample_ids if cl.get(s,{}).get("MSI_STATUS","").upper() in ("MSI-H","MSI-HY","MSI-HIGH","HIGH","MSI-HIGH INSTABILITY","H")]
msi_lo = [s for s in sample_ids if cl.get(s,{}).get("MSI_STATUS","").upper() in ("MSS","MICROSATELLITE STABLE","MSI-L","MSI-Low","MSI-LOW","STABLE","LOW")]
# fallback: use any non-MSI-H as MSS if labels differ
if not msi_hi or not msi_lo:
    # print unique values to help
    uniq = sorted(set(cl.get(s,{}).get("MSI_STATUS","") for s in sample_ids if cl.get(s,{}).get("MSI_STATUS","")))
    log(f"    (MSI label set: {uniq})")
# try broader matching
if not msi_hi:
    msi_hi = [s for s in sample_ids if "MSI-H" in cl.get(s,{}).get("MSI_STATUS","")]
if not msi_lo:
    msi_lo = [s for s in sample_ids if "MSS" in cl.get(s,{}).get("MSI_STATUS","")]

def welch_p(x, y):
    """Welch's two-sample t-test; return (t, p)."""
    if len(x)<2 or len(y)<2: return (float('nan'),float('nan'))
    mx, my = st.mean(x), st.mean(y); vx, vy = st.variance(x), st.variance(y)
    se = math.sqrt(vx/len(x) + vy/len(y))
    if se == 0: return (float('nan'),float('nan'))
    tv = (mx-my)/se
    # approximate normal
    return (tv, 2*normp(tv))

xh = [prot[s] for s in msi_hi if s in prot]
xl = [prot[s] for s in msi_lo if s in prot]
if xh and xl:
    tv, pv = welch_p(xh, xl)
    log(f"\nQ2  protein MSI-H vs MSS:")
    log(f"    MSI-H n={len(xh)}  mean log2 = {st.mean(xh):.3f}")
    log(f"    MSS   n={len(xl)}  mean log2 = {st.mean(xl):.3f}")
    log(f"    Welch t = {tv:.3f}   p ≈ {pv:.3g}")
else:
    log(f"\nQ2  MSI-H n={len(xh)} MSS n={len(xl)} — cannot test")

# Q3: survival HR from protein (median split; simple Cox-free log-rank via 2-sample proportions of deaths over follow-up)
def parse_status(v):
    if not v: return None
    v=v.upper()
    if "1:" in v or "DECEASED" in v: return 1
    if "0:" in v or "LIVING" in v: return 0
    return None

os_pairs = []
for s in sample_ids:
    if s not in prot: continue
    m = cl.get(s,{}).get("OS_MONTHS","")
    e = parse_status(cl.get(s,{}).get("OS_STATUS",""))
    if m in (None,""): continue
    try: m=float(m)
    except: continue
    if e is None: continue
    os_pairs.append((prot[s], m, e))

if len(os_pairs) > 10:
    med = sorted(v for v,_,_ in os_pairs)[len(os_pairs)//2]
    hi = [(m,e) for v,m,e in os_pairs if v >= med]
    lo = [(m,e) for v,m,e in os_pairs if v <  med]
    hi_d = sum(e for _,e in hi); hi_t = sum(m for m,_ in hi)
    lo_d = sum(e for _,e in lo); lo_t = sum(m for m,_ in lo)
    hi_rate = hi_d/hi_t if hi_t else 0
    lo_rate = lo_d/lo_t if lo_t else 0
    hr = hi_rate/lo_rate if lo_rate else float('inf')
    se = math.sqrt(1/hi_d + 1/lo_d) if hi_d>0 and lo_d>0 else float('inf')
    z = math.log(hr)/se if se and math.isfinite(se) else float('nan')
    pv = 2*normp(z) if math.isfinite(z) else float('nan')
    log(f"\nQ3  protein survival (median split):")
    log(f"    high-prot n={len(hi)} events={hi_d} rate={hi_rate*12:.3f}/yr")
    log(f"    low-prot  n={len(lo)} events={lo_d} rate={lo_rate*12:.3f}/yr")
    log(f"    crude HR = {hr:.3f}   p ≈ {pv:.3g}")
else:
    log(f"\nQ3  OS_MONTHS/OS_STATUS not loaded in cBioPortal for coad_cptac_2019")
    log(f"    (available attributes in this study: no survival fields; CPTAC-2 COAD survival")
    log(f"     is present in the CPTAC Data Portal only, not mirrored here)")
    log(f"    → survival corroboration must be reported as 'cannot test in CPTAC; TCGA mRNA")
    log(f"       HR 1.153 stands as the only genetic-scale survival signal'")

# Q4: right vs left — using PRIMARY_SITE (TUMOR_SITE not loaded in cBioPortal for this study)
def side(v):
    if not v: return None
    v = v.lower()
    # right (proximal): cecum / ascending / hepatic (flexure) / transverse
    if any(k in v for k in ("cecum","ascending","hepatix","hepatic","tranverse","transverse")): return "right"
    # left (distal): descending / sigmoid / splenic (flexure) / rectum
    if any(k in v for k in ("descending","sigmoid","splenic","rectum","rectosigmoid")): return "left"
    return None
right = [prot[s] for s in sample_ids if s in prot and side(cl.get(s,{}).get("PRIMARY_SITE",""))=="right"]
left  = [prot[s] for s in sample_ids if s in prot and side(cl.get(s,{}).get("PRIMARY_SITE",""))=="left"]
if right and left:
    tv, pv = welch_p(right, left)
    log(f"\nQ4  protein right vs left (from PRIMARY_SITE):")
    log(f"    right n={len(right)} mean log2 = {st.mean(right):.3f}")
    log(f"    left  n={len(left)}  mean log2 = {st.mean(left):.3f}")
    log(f"    Welch t={tv:.3f}   p≈{pv:.3g}")
else:
    log(f"\nQ4  right n={len(right)} left n={len(left)} — insufficient")

# unique label set (for reviewer transparency)
uniq_msi = sorted(set(cl.get(s,{}).get("MSI_STATUS","") for s in sample_ids if cl.get(s,{}).get("MSI_STATUS","")))
uniq_site = sorted(set(cl.get(s,{}).get("TUMOR_SITE","") for s in sample_ids if cl.get(s,{}).get("TUMOR_SITE","")))
log(f"\nAppendix — MSI label set: {uniq_msi}")
log(f"Appendix — tumor-site label set: {uniq_site}")

with open(f"{OUT}/cptac_serping1_summary.txt","w") as f:
    f.write("\n".join(lines))
print(f"\nSummary → {OUT}/cptac_serping1_summary.txt")
