import zipfile, gzip, sys
from math import sqrt, exp, erf
from pyliftover import LiftOver

lo = LiftOver("02_Data/GWAS/hg19ToHg38.over.chain.gz")
BBJ_ZIP = "02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
inst = []
last = {}
with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_INNER), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c:i for i,c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
            pv = float(p[ix["p.value"]]); b = float(p[ix["BETA"]]); se = float(p[ix["SE"]])
        except (ValueError, IndexError): continue
        if pv >= 5e-8: continue
        if ch in last and abs(pos-last[ch]) < 1_000_000: continue
        last[ch] = pos
        # liftover hg19 -> hg38
        res = lo.convert_coordinate("chr"+str(ch), pos, "+")
        if not res: res = lo.convert_coordinate(str(ch), pos, "+")
        if not res: continue
        pos38 = res[0][1]
        inst.append((ch,pos38,p[ix["Allele1"]],p[ix["Allele2"]],b,se,pv))
print(f"CRC instruments (p<5e-8, 1Mb clump, lifted): {len(inst)}")

target = {(c,p):i for i,(c,p,_,_,_,_,_) in enumerate(inst)}
pq = [None]*len(inst)
PQ = "02_Data/pQTL/SERPING1_pqtl.tsv.gz"
with gzip.open(PQ, "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {c:i for i,c in enumerate(hdr)}
    for line in fh:
        p = line.rstrip("\n").split("\t")
        try:
            ch = int(float(p[ix["chromosome"]])); pos = int(float(p[ix["base_pair_location"]]))
        except (ValueError, IndexError): continue
        if (ch,pos) in target:
            i = target[(ch,pos)]
            pq[i] = (p[ix["effect_allele"]], p[ix["other_allele"]], float(p[ix["beta"]]), float(p[ix["standard_error"]]))

wald=[]; se_wald=[]; used=[]
for i,(ch,pos,a1,a2,b_crc,se_crc,pv) in enumerate(inst):
    if pq[i] is None: continue
    ea,oa,b_pq,se_pq = pq[i]
    if ea==a2: b_al=b_pq
    elif ea==a1: b_al=-b_pq
    else: continue
    wald.append(b_al/b_crc); se_wald.append(abs(se_pq/b_crc)); used.append((ch,pos,pv,b_crc,b_al))

n=len(wald)
print(f"reverse-MR usable instruments: {n}")
if n==0: sys.exit(0)
wsum=sum(1/s**2 for s in se_wald)
b_ivw=sum(w/s**2 for w,s in zip(wald,se_wald))/wsum
se_ivw=sqrt(1/wsum)
z=b_ivw/se_ivw
p_ivw=1-erf(abs(z)/sqrt(2))
print(f"IVW beta(CRC->SERPING1 protein, per logOR CRC) = {b_ivw:.4f}  se={se_ivw:.4f}  z={z:.3f}  p={p_ivw:.4g}")
print(f"per-allele protein change per CRC logOR: exp={exp(b_ivw):.4f}")
for ch,pos,pv,b_crc,b_al in used: print(f"  chr{ch}:{pos} pCRC={pv:.1e} bCRC={b_crc:.3f} bPq_aligned={b_al:.3f}")
