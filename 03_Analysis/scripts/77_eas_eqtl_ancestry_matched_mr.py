"""Ancestry-matched East Asian eQTL -> CRC Wald MR (SERPING1).

Exposure: MAEEA browser (biosino.org/maeea) cis-eQTL summary stats, GRCh38,
beta/SE in SD units (Zhu et al. ng.3538 rescaling), beta reported PER REF allele.
Outcome: BBJ CRC (hg19) from coloc_serping1.tsv, beta harmonized to EA.
Allele convention verified against Ensembl + JCTF original slope + eQTLGen Z:
expression-increasing allele = ALT (G at rs28362951, C at rs34052104, A at rs4926).
MAEEA meta includes CBEA + JCTF -> not independent of CBEA; report MAEEA primary,
CBEA Chinese-only component as sensitivity. Single-lead Wald; F = (beta/SE)^2.
"""
import csv, math
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
nd = NormalDist()

# hg19 positions of the three V480M-haplotype leads (BBJ / coloc file build)
HG19 = {"rs34052104": "57384519", "rs28362951": "57372526", "rs4926": "57381989"}
# ref allele per variant (GRCh38, Ensembl-verified); browser beta is per REF
REF = {"rs34052104": "A", "rs28362951": "A", "rs4926": "G"}
# BBJ CRC effect allele in coloc_serping1.tsv (EA column) at these positions
CRC_EA = {"rs34052104": "A", "rs28362951": "A", "rs4926": "G"}


def load_crc():
    rows = list(csv.DictReader(open(DATA / "coloc_serping1.tsv", encoding="utf-8"), delimiter="\t"))
    out = {}
    for r in rows:
        for v, pos in HG19.items():
            if r["POS"] == pos:
                assert r["EA"] == CRC_EA[v], f"EA mismatch {v}: {r['EA']}"
                out[v] = (float(r["beta_crc"]), float(r["se_crc"]), float(r["p_crc"]))
    return out


def load_browser(cohort):
    rows = list(csv.DictReader(open(DATA / "maeea_serping1_cis_browser.tsv", encoding="utf-8"), delimiter="\t"))
    out = {}
    for r in rows:
        if r["cohort"] == cohort and r["variantId"] in HG19:
            assert r["ref"] == REF[r["variantId"]], f"ref mismatch {r['variantId']}"
            out[r["variantId"]] = (float(r["beta"]), float(r["se"]), float(r["p"]), r["frequency"])
    return out


def wald(b_out, se_out, b_exp, se_exp):
    # both betas per the SAME allele (REF). logOR per SD expression increase = b_out/b_exp
    lr = b_out / b_exp
    se = abs(lr) * math.sqrt((se_out / b_out) ** 2 + (se_exp / b_exp) ** 2)
    z = lr / se
    p = 2 * (1 - nd.cdf(abs(z)))
    return dict(OR=math.exp(lr), lo=math.exp(lr - 1.96 * se), hi=math.exp(lr + 1.96 * se),
                P=p, logOR=lr, se_logOR=se, F_exposure=(b_exp / se_exp) ** 2)


def main():
    crc = load_crc()
    # cross-check: pQTL Wald must reproduce manuscript OR 1.101
    pqtl = list(csv.DictReader(open(DATA / "coloc_serping1.tsv", encoding="utf-8"), delimiter="\t"))
    lead = next(r for r in pqtl if r["POS"] == HG19["rs34052104"])
    pqtl_or = math.exp(float(lead["beta_crc"]) / float(lead["beta_pqtl"]))
    assert abs(pqtl_or - 1.101) < 0.002, f"pQTL cross-check failed: {pqtl_or}"
    print(f"[cross-check] pQTL Wald rs34052104 OR={pqtl_or:.4f} (manuscript 1.101) OK")

    results = []
    for cohort in ["MAEEA", "CBEA", "JCTF"]:
        exp = load_browser(cohort)
        if not exp:
            print(f"[{cohort}] no SERPING1 lead records in browser extract (JCTF not listed)")
            continue
        for v in HG19:
            if v not in exp or v not in crc:
                continue
            be, se, pe, freq = exp[v]
            bo, so, po = crc[v]
            w = wald(bo, so, be, se)
            row = dict(cohort=cohort, variant=v, beta_exp_per_REF=be, se_exp=se, p_exp=pe,
                       freq_ref=freq, beta_crc=bo, se_crc=so, p_crc=po, **w)
            results.append(row)
            print(f"[{cohort} {v}] OR {w['OR']:.3f} ({w['lo']:.3f}-{w['hi']:.3f}) "
                  f"P={w['P']:.3e} F={w['F_exposure']:.1f}")

    out = DATA / "eas_eqtl_ancestry_matched_mr.tsv"
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(results[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(results)
    print("saved", out)
    print("\nReference: eQTLGen EUR OR 1.430 (1.189-1.721) P=1.50e-4")
    print("NOTE: MAEEA meta includes CBEA+JCTF -> not independent of CBEA.")
    print("NOTE: browser lists significant cis pairs only; single-lead Wald valid, coloc needs full nominal stats.")


if __name__ == "__main__":
    main()
