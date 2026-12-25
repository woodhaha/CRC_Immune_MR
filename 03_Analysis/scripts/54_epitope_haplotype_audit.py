from pathlib import Path
#!/usr/bin/env python3
"""50 — Epitope / single-haplotype audit of the SERPING1 instrument.

Why this exists
---------------
The manuscript's headline result (CKB SomaScan pQTL, OR 1.101, P = 1.58e-4,
FDR 0.027; full delta-method SE, 2026-12-11 unification) and its claimed
orthogonal confirmations all sit on ONE ~10 kb
haplotype block at chr11q12.1.  This script establishes that, from local data
plus Ensembl REST, and reports the effect each resource assigns to the same
haplotype so the manuscript's interpretation can be checked.

Findings (reproduced by running this script):
  * rs4926 is a SERPING1 missense variant (V480M) inside the gene body.
  * rs4926, rs34052104 (CKB lead), rs10896632 (ProteoNexus lead) and
    rs28362951 (eQTLGen lead) are one haplotype: r2 = 1.00/0.98/0.97/0.95-0.98.
  * Minor-allele frequencies match across all four (JPT 0.0673 for both rs4926-A
    and rs28362951-G), fixing the phase:
        V480M haplotype = rs4926-A = rs34052104-C = rs10896632-A = rs28362951-G
  * Effect of that haplotype on measured SERPING1:
        CKB SomaScan  (aptamer, EAS n=3,965)   +1.138   (F = 1295)
        ProteoNexus Olink (antibody, EUR n=33,325)  -0.193
      -> opposite sign, 6x magnitude difference, same variant.
  * Effect on SERPING1 mRNA (eQTLGen whole blood, EUR n=31,568; consortium 31,684): Z = +34.0
      -> mRNA rises on the V480M haplotype (artifact-immune layer).
  * Effect on CRC (BBJ, 8,305 cases): log-OR = +0.1092, P = 1.46e-4.
  * Both CKB aptamers for SERPING1 carry the identical outcome P (1.45e-4 /
    1.46e-4) because they share the same haplotype; they differ only in the
    exposure sign (seq.13710.6 OR 1.101 vs seq.4479.14 OR 0.878).

Interpretation: two different binding reagents (aptamer vs antibody) assign
opposite signs to a missense variant.  That is the definition of a cis-epitope
(reagent-binding) effect, so the protein-layer MR estimate is not an abundance
effect.  The mRNA layer is unaffected and is the only artifact-immune genetic
evidence in the current design.

Read-only apart from 03_Analysis/data/serping1_haplotype_audit.tsv.
"""
import csv, gzip, io, json, math, tarfile, urllib.request, zipfile

from scipy import stats

PROJ = str(Path(__file__).resolve().parents[2])
CKB = f"{PROJ}/02_Data/pQTL/SERPING1_pqtl.tsv.gz"
PN = f"{PROJ}/02_Data/pQTL/SERPING1_proteonexus_pqtl.gz"
EQ = f"{PROJ}/02_Data/eQTL/eqtlgen_cis_signif.txt.gz"
BBJ_ZIP = f"{PROJ}/02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_IN = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
OUT = f"{PROJ}/03_Analysis/data/serping1_haplotype_audit.tsv"

# (resource, platform, ancestry, variant, build, position, exposure effect allele)
HAPLOTYPE = {
    "rs4926": "A", "rs34052104": "C", "rs10896632": "A", "rs28362951": "G",
}


def rest(url):
    req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=40))


rows = []

# ---- 1. consequence of each variant -------------------------------------
print("=== variant annotation ===")
for rs in HAPLOTYPE:
    v = rest(f"https://rest.ensembl.org/vep/human/id/{rs}")[0]
    gene = sorted({t.get("gene_symbol", "") for t in v["transcript_consequences"]})
    rows.append(dict(check="consequence", variant=rs, value=v["most_severe_consequence"],
                     detail=",".join(gene)))
    print(f"  {rs:<12} {v['most_severe_consequence']:<24} {','.join(gene)}")

# ---- 2. pairwise LD against the missense variant ------------------------
print("\n=== LD with rs4926 (1000G) ===")
for pop in ("EAS", "EUR"):
    for rs in ("rs34052104", "rs10896632", "rs28362951"):
        d = rest(f"https://rest.ensembl.org/ld/human/pairwise/rs4926/{rs}"
                 f"?population_name=1000GENOMES:phase_3:{pop}")
        rows.append(dict(check="LD", variant=f"rs4926-{rs}", value=f"r2={d[0]['r2']}",
                         detail=f"D'={d[0]['d_prime']} pop={pop}"))
        print(f"  {pop}  rs4926 vs {rs}: r2={d[0]['r2']} D'={d[0]['d_prime']}")

# ---- 3. allele frequencies, to fix the phase ---------------------------
print("\n=== minor-allele frequency (phase check) ===")
for rs in HAPLOTYPE:
    d = rest(f"https://rest.ensembl.org/variation/human/{rs}?pops=1")
    for p in d["populations"]:
        if p["population"] in ("1000GENOMES:phase_3:EAS", "1000GENOMES:phase_3:EUR",
                               "1000GENOMES:phase_3:JPT", "1000GENOMES:phase_3:CHB"):
            rows.append(dict(check="AF", variant=rs, value=p["allele"],
                             detail=f"{p['population'].split(':')[-1]}={p['frequency']:.4f}"))
            print(f"  {rs:<12} {p['population'].split(':')[-1]:<4} {p['allele']} {p['frequency']:.4f}")

# ---- 4. exposure effect each resource assigns to the V480M haplotype ----
print("\n=== exposure effects on the shared haplotype ===")

with gzip.open(CKB, "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t"); ix = {c: i for i, c in enumerate(h)}
    lead = min((l.rstrip("\n").split("\t") for l in fh
                if l.split("\t")[ix["chromosome"]] == "11"),
               key=lambda r: float(r[ix["p_value"]]))
b, se = float(lead[ix["beta"]]), float(lead[ix["standard_error"]])
print(f"  CKB SomaScan   {lead[ix['variant_id']]}  effect_allele={lead[ix['effect_allele']]} "
      f"AF={lead[ix['effect_allele_frequency']]} beta={b:.4f} F={(b/se)**2:.0f}")
rows.append(dict(check="exposure", variant="CKB SomaScan (EAS n=3965)", value=f"beta={b:.4f}",
                 detail=f"effect_allele={lead[ix['effect_allele']]} AF={lead[ix['effect_allele_frequency']]} F={(b/se)**2:.0f}"))

pn = gzip.open(PN, "rb").read()
try:
    tf = tarfile.open(fileobj=io.BytesIO(pn)); m = [x for x in tf.getmembers() if x.isfile()][0]
    pn = tf.extractfile(m).read()
except tarfile.TarError:
    pass
hdr = pn.decode().split("\n", 1)[0].split("\t")
pix = {c: i for i, c in enumerate(hdr)}
pnrow = None
for line in pn.decode().splitlines()[1:]:
    f = line.split("\t")
    if f[pix["chr"]] == "11" and f[pix["rs"]].replace("rs", "") == "10896632":
        pnrow = f
        break
if pnrow:
    b2 = float(pnrow[pix["beta"]])
    print(f"  ProteoNexus Olink  rs{pnrow[pix['rs']]}  allele1={pnrow[pix['allele1']]} "
          f"af={pnrow[pix['af']]} beta={b2:.4f} n_obs={pnrow[pix['n_obs']]}")
    rows.append(dict(check="exposure", variant="ProteoNexus Olink (EUR n=33325)", value=f"beta={b2:.4f}",
                     detail=f"allele1={pnrow[pix['allele1']]} af={pnrow[pix['af']]} n_obs={pnrow[pix['n_obs']]}"))

eqtop = None
with gzip.open(EQ, "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t"); eix = {c: i for i, c in enumerate(h)}
    best = None
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[eix["GeneSymbol"]] != "SERPING1":
            continue
        if best is None or float(f[eix["Pvalue"]]) < float(best[eix["Pvalue"]]):
            best = f
eqtop = best
print(f"  eQTLGen mRNA   {eqtop[eix['SNP']]} chr{eqtop[eix['SNPChr']]}:{eqtop[eix['SNPPos']]} "
      f"assessed={eqtop[eix['AssessedAllele']]} Z={eqtop[eix['Zscore']]} P={eqtop[eix['Pvalue']]}")
rows.append(dict(check="exposure", variant="eQTLGen mRNA (EUR n=31568)",
                 value=f"Z={eqtop[eix['Zscore']]}",
                 detail=f"{eqtop[eix['SNP']]} assessed={eqtop[eix['AssessedAllele']]} P={eqtop[eix['Pvalue']]}"))

# ---- 5. the outcome, once, at the shared position ----------------------
want = {57_390_302, 57_384_519}
got = {}
with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_IN), "rt") as fh:
    h = fh.readline().rstrip("\n").split("\t"); bx = {c: i for i, c in enumerate(h)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        try:
            if int(float(f[bx["CHR"]])) != 11:
                continue
            pos = int(float(f[bx["POS"]]))
        except ValueError:
            continue
        if pos in want:
            got[pos] = f
print("\n=== BBJ CRC outcome at the shared haplotype ===")
for pos, f in sorted(got.items()):
    print(f"  chr11:{pos}  {f[bx['SNPID']]}  Allele1/2={f[bx['Allele1']]}/{f[bx['Allele2']]} "
          f"AF_Allele2={float(f[bx['AF_Allele2']]):.4f} beta={float(f[bx['BETA']]):+.4f} "
          f"se={float(f[bx['SE']]):.4f} p={float(f[bx['p.value']]):.2e}")
    rows.append(dict(check="outcome", variant=f"BBJ CRC chr11:{pos}", value=f"beta={float(f[bx['BETA']]):+.4f}",
                     detail=f"{f[bx['SNPID']]} A1/A2={f[bx['Allele1']]}/{f[bx['Allele2']]} AF2={float(f[bx['AF_Allele2']]):.4f} p={float(f[bx['p.value']]):.2e}"))

# ---- 6. ProteoNexus: lead alone vs the 2-SNP IVW ------------------------
print("\n=== ProteoNexus: per-instrument vs the reported IVW ===")
ivw = [(57_390_302, "rs10896632"), (58_202_974, "rs17474904")]
ratios = []
for pos, rs in ivw:
    e = None
    for line in pn.decode().splitlines()[1:]:
        f = line.split("\t")
        if f[pix["chr"]] == "11" and int(f[pix["ps"]]) == pos:
            e = f
            break
    o = got.get(pos) or None
    if o is None:
        with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_IN), "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t"); bx2 = {c: i for i, c in enumerate(h)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                try:
                    if int(float(f[bx2["CHR"]])) == 11 and int(float(f[bx2["POS"]])) == pos:
                        o, bx = f, bx2
                        break
                except ValueError:
                    continue
    if e is None or o is None:
        print(f"  {rs}: missing (exp={e is not None} out={o is not None})")
        continue
    b_exp = float(e[pix["beta"]])
    se_exp = float(e[pix["se"]])
    b_out = float(o[bx["BETA"]]) if o[bx["Allele2"]] == e[pix["allele1"]] else -float(o[bx["BETA"]])
    se_out = float(o[bx["SE"]])
    wr = b_out / b_exp
    se_wr = se_out / abs(b_exp)   # IVW 权重用一阶近似（与 23_ 一致）
    # 单工具报告口径：full delta-method SE（含暴露不确定项），与 04_/77_ 一致
    se_full = se_wr if b_out == 0 else abs(wr) * math.sqrt((se_out / b_out) ** 2 + (se_exp / b_exp) ** 2)
    pv = 2 * stats.norm.sf(abs(wr / se_full))
    ratios.append((rs, wr, se_wr))
    print(f"  {rs:<13} b_exp={b_exp:+.4f} b_out={b_out:+.4f} WaldOR={math.exp(wr):.3f} "
          f"({math.exp(wr-1.96*se_full):.3f}-{math.exp(wr+1.96*se_full):.3f}) p={pv:.2e}")
    rows.append(dict(check="eur_iv", variant=rs, value=f"OR={math.exp(wr):.3f}",
                     detail=f"b_exp={b_exp:+.4f} b_out={b_out:+.4f} p={pv:.2e}"))
if len(ratios) == 2:
    w = [1 / s ** 2 for _, _, s in ratios]
    b = sum(wi * r[1] for wi, r in zip(w, ratios)) / sum(w)
    se = math.sqrt(1 / sum(w))
    Q = sum(wi * (r[1] - b) ** 2 for wi, r in zip(w, ratios))
    print(f"  IVW (as reported) OR={math.exp(b):.3f} ({math.exp(b-1.96*se):.3f}-{math.exp(b+1.96*se):.3f}) "
          f"p={2*stats.norm.sf(abs(b/se)):.2e}  Q={Q:.2f} df=1 p={stats.chi2.sf(Q,1):.4f} I2={max(0,(Q-1)/Q)*100:.0f}%")
    rows.append(dict(check="eur_iv", variant="IVW (2 SNPs, as reported)", value=f"OR={math.exp(b):.3f}",
                     detail=f"p={2*stats.norm.sf(abs(b/se)):.2e} Q={Q:.2f} p_Q={stats.chi2.sf(Q,1):.4f} I2={max(0,(Q-1)/Q)*100:.0f}%"))

with open(OUT, "w", newline="", encoding="utf-8") as fh:
    wtr = csv.DictWriter(fh, fieldnames=["check", "variant", "value", "detail"], delimiter="\t")
    wtr.writeheader(); wtr.writerows(rows)
print(f"\n-> {OUT}  ({len(rows)} rows)")
