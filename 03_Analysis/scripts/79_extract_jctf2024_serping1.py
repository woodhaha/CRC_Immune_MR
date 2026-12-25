"""Extract JCTF 2024 (Wang QS Nat Genet, n=1,019) SERPING1 cis-eQTL full nominal
summary stats from NBDC hum0343.v3.qtl.v1.zip (unrestricted access).
Member: hum0343.v3.eqtl.v1/eqtl_sumstats_wang_qs_et_al_2024_japan_covid19_taskforce.tsv.gz
GTEx-style: slope/slope_se per ALT allele, maf, pval_nominal, pip_fm, pip_susie, ref_is_minor.
Output: 03_Analysis/data/jctf2024_serping1_cis_eqtl.tsv
"""
import zipfile, gzip, io, csv
from pathlib import Path

ZIP = Path(__file__).resolve().parents[2] / "02_Data" / "external" / "hum0343" / "hum0343.v3.qtl.v1.zip"
MEMBER = "hum0343.v3.qtl.v1/hum0343.v3.eqtl.v1/eqtl_sumstats_wang_qs_et_al_2024_japan_covid19_taskforce.tsv.gz"
OUT = Path(__file__).resolve().parent.parent / "data" / "jctf2024_serping1_cis_eqtl.tsv"


def main():
    z = zipfile.ZipFile(ZIP)
    n = 0
    kept = 0
    hdr = None
    with z.open(MEMBER) as raw, gzip.GzipFile(fileobj=raw) as f:
        reader = io.TextIOWrapper(f, encoding="utf-8")
        for line in reader:
            n += 1
            if n == 1:
                hdr = line.rstrip("\n")
                continue
            if "SERPING1" in line or "ENSG00000149131" in line:
                kept += 1
                if kept == 1:
                    OUT.write_text(hdr + "\n", encoding="utf-8")
                with open(OUT, "a", encoding="utf-8") as fh:
                    fh.write(line)
            if n % 5_000_000 == 0:
                print("scanned", n, "kept", kept, flush=True)
    print("DONE scanned", n, "SERPING1 rows", kept, "->", OUT)
    rows = list(csv.DictReader(open(OUT, encoding="utf-8"), delimiter="\t"))
    rows.sort(key=lambda r: float(r["pval_nominal"]))
    print("TOP 6 by nominal P:")
    for r in rows[:6]:
        print(" ", r["rsid"], "p", r["pval_nominal"], "slope", r["slope"],
              "se", r["slope_se"], "maf", r["maf"], "pip_fm", r["pip_fm"], "pip_susie", r["pip_susie"])
    for v in ["rs34052104", "rs28362951", "rs4926", "rs3758919"]:
        for r in rows:
            if r["rsid"] == v:
                print(v, "p", r["pval_nominal"], "slope", r["slope"], "se", r["slope_se"],
                      "maf", r["maf"], "pip_fm", r["pip_fm"])
                break


if __name__ == "__main__":
    main()
