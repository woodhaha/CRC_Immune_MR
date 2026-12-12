"""
Real "omics SMR plot" for SERPING1 (eQTL) -> colorectal cancer (GWAS).

Omics SMR plot = SMR effect plot: GWAS effect size (y) vs eQTL effect size (x)
for cis-SNPs of one gene, coloured by LD r^2 with the top cis-eQTL (from a
reference panel). Top cis-eQTL = red triangle; orange dashed line = SMR estimate
b_SMR = b_GWAS / b_eQTL of the top SNP.

Data (all real, East Asian population-matched):
  eQTL : Wang QS 2024 Nat Genet (Japan COVID-19 Task Force, whole blood, n=1,019)
         -> 03_Analysis/data/jctf2024_serping1_cis_eqtl.tsv
         (slope / slope_se per ALT allele)
  GWAS : BioBank Japan CRC, Sakaue & Kanai 2020 (East Asian, n=167,691)
         -> 02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip  (BETA/SE per Allele2, hg19)
  LD   : 1000 Genomes phase3 chr11 (hs37d5/hg19), EAS samples only
         -> C:/Users/woodh/Documents/databases/1000G/1000G_chr11.vcf.gz + panel

Outputs:
  03_Analysis/data/serping1_smr_locus.tsv   (harmonised eQTL x GWAS x LD table)
  03_Analysis/figures/serping1_omics_smr_plot.png
"""
import gzip, zipfile, csv, os, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent.parent   # F:/Researching/CRC_Immune_MR
EQTL = ROOT / "03_Analysis/data/jctf2024_serping1_cis_eqtl.tsv"
BBJ_ZIP = ROOT / "02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
VCF = Path(r"C:/Users/woodh/Documents/databases/1000G/1000G_chr11.vcf.gz")
PANEL = Path(r"C:/Users/woodh/Documents/databases/1000G/1000G_panel.txt")
OUT_TSV = ROOT / "03_Analysis/data/serping1_smr_locus.tsv"
OUT_PNG = ROOT / "03_Analysis/figures/serping1_omics_smr_plot.png"
PAIRWISE_LD = ROOT / "03_Analysis/data/serping1_smr_pairwise_ld.tsv"

LO, HI = 56_300_000, 58_700_000   # SERPING1 +/- ~1.3Mb (hg19)


def complement(a):
    return {"A": "T", "T": "A", "C": "G", "G": "C"}.get(a, a)


def harmonize(alt, ref, a1, a2, beta):
    """Return GWAS beta aligned to (alt=effect, ref=other). a2 = BBJ effect allele."""
    if alt == a2 and ref == a1:
        return beta
    if alt == a1 and ref == a2:
        return -beta
    # strand-flip (complement)
    if alt == complement(a2) and ref == complement(a1):
        return beta
    if alt == complement(a1) and ref == complement(a2):
        return -beta
    return None   # ambiguous / multiallelic


# ---- 1) load eQTL ------------------------------------------------------
def load_eqtl():
    rows = {}
    with open(EQTL, encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for d in r:
            vid = d["variant_id_hg19"]          # 11:POS:REF:ALT
            ch, pos, ref, alt = vid.split(":")
            pos = int(pos)
            rows[pos] = {
                "rsid": d["rsid"], "ref": ref, "alt": alt,
                "b_eqtl": float(d["slope"]), "se_eqtl": float(d["slope_se"]),
                "maf": float(d["maf"]), "p_eqtl": float(d["pval_nominal"]),
            }
    return rows


# ---- 2) stream BBJ chr11 region (cache) ---------------------------------
def load_bbj():
    cache = ROOT / "03_Analysis/data/bbj_serping1_locus.tsv"
    if cache.exists():
        bbj = {}
        with open(cache, encoding="utf-8") as f:
            r = csv.DictReader(f, delimiter="\t")
            for d in r:
                bbj[int(d["POS"])] = {"a1": d["A1"], "a2": d["A2"],
                                      "beta": float(d["BETA"]), "se": float(d["SE"]),
                                      "af2": float(d["AF"]), "p": float(d["P"])}
        print(f"BBJ (cached) region SNPs: {len(bbj)}")
        return bbj
    bbj = {}
    hdr = None
    n = 0
    with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_INNER), "rt") as f:
        for line in f:
            if hdr is None:
                hdr = line.rstrip("\n").split("\t")
                ix = {c: i for i, c in enumerate(hdr)}
                print("BBJ header:", hdr)
                continue
            p = line.rstrip("\n").split("\t")
            n += 1
            try:
                ch = int(float(p[ix["CHR"]])); pos = int(float(p[ix["POS"]]))
            except (ValueError, IndexError):
                continue
            if ch != 11:
                if ch > 11:
                    break
                continue
            if not (LO <= pos <= HI):
                continue
            bbj[pos] = {"a1": p[ix["Allele1"]], "a2": p[ix["Allele2"]],
                        "beta": float(p[ix["BETA"]]), "se": float(p[ix["SE"]]),
                        "af2": float(p[ix["AF_Allele2"]]), "p": float(p[ix["p.value"]])}
            if n % 2_000_000 == 0:
                print("  scanned", n, "lines, chr11 region hits", len(bbj), flush=True)
    print(f"BBJ streamed {n} lines, region SNPs: {len(bbj)}")
    with open(cache, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["POS", "A1", "A2", "BETA", "SE", "AF", "P"])
        for pos in sorted(bbj):
            b = bbj[pos]
            w.writerow([pos, b["a1"], b["a2"], b["beta"], b["se"], b["af2"], b["p"]])
    return bbj


# ---- 3) merge eQTL x GWAS (harmonise GWAS onto eQTL ALT allele) --------
def merge(eqtl, bbj):
    out = []
    for pos, e in eqtl.items():
        b = bbj.get(pos)
        if b is None:
            continue
        bg = harmonize(e["alt"], e["ref"], b["a1"], b["a2"], b["beta"])
        if bg is None:
            continue
        out.append((pos, e["rsid"], e["ref"], e["alt"], e["b_eqtl"], e["se_eqtl"],
                    e["maf"], e["p_eqtl"], bg, b["se"], b["p"]))
    out.sort(key=lambda x: x[7])   # by eQTL p
    return out


# ---- 4) LD r^2 with top cis-eQTL from 1000G EAS ------------------------
def ld_corr(top_pos, eqtl, merged_positions):
    """Signed LD (r) and r^2 with the top cis-eQTL, dosage coded on the eQTL
    effect (ALT) allele. 1000G EAS samples only."""
    eas = set()
    with open(PANEL, encoding="utf-8") as f:
        f.readline()
        for line in f:
            s = line.split()
            if s[2] == "EAS":
                eas.add(s[0])
    want = {p: eqtl[p] for p in merged_positions}   # pos -> {ref, alt}
    dosages = {}        # pos -> effect-allele dosage
    top_dos = None
    col_idx = None
    n_reg = 0
    with gzip.open(VCF, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samp = line.rstrip("\n").split("\t")[9:]
                col_idx = [i for i, s in enumerate(samp) if s in eas]
                print(f"EAS samples in VCF: {len(col_idx)}")
                continue
            p = line.rstrip("\n").split("\t")
            ch, pos = p[0], int(p[1])
            if ch != "11":
                continue
            if pos < LO:
                continue
            if pos > HI:
                break
            if pos not in want:
                continue
            ref_v, alts = p[3], p[4]
            if "," in alts:          # skip multiallelic
                continue
            alt_v = alts
            e = want[pos]
            ref_e, alt_e = e["ref"], e["alt"]
            # decide flip so dosage counts the eQTL effect (ALT) allele
            if alt_v == alt_e:
                flip = False
            elif alt_v == ref_e:
                flip = True
            elif alt_v == complement(alt_e):
                flip = False
            elif alt_v == complement(ref_e):
                flip = True
            else:
                continue             # allele mismatch / ambiguous
            gt = [p[9:][i].split(":")[0] for i in col_idx]
            dos = np.array([g.count("1") if g in ("0|0", "0|1", "1|0", "1|1") else np.nan
                            for g in gt], dtype=float)
            if flip:
                dos = 2.0 - dos
            dosages[pos] = dos
            if pos == top_pos:
                top_dos = dos
            n_reg += 1
    if top_dos is None:
        raise RuntimeError(f"top SNP {top_pos} not found in 1000G VCF")
    r2, rs = {}, {}
    for pos, dos in dosages.items():
        m = ~(np.isnan(dos) | np.isnan(top_dos))
        if m.sum() < 50:
            r2[pos] = rs[pos] = np.nan
            continue
        r = np.corrcoef(dos[m], top_dos[m])[0, 1]
        rs[pos] = r
        r2[pos] = r * r
    r2[top_pos] = rs[top_pos] = 1.0
    print(f"LD (signed) computed for {len(r2)} SNPs (region variants parsed: {n_reg})")
    return r2, rs


def heidi(merged, r2, rs):
    """HEIDI heterogeneity test (Zhu 2016): single causal variant vs linkage.

    T = sum_i (bhat_i - bhat_top)^2 / var(bhat_i - bhat_top), chi^2 with m df.
    Instruments: cis-eQTLs with p_eQTL < 1.57e-3 and 0.05 < r^2(top) < 0.9, cap 20.
    """
    from scipy.stats import chi2
    top = merged[0]
    b_et, se_et = top[4], top[5]
    b_gt, se_gt = top[8], top[9]
    bhat_t = b_gt / b_et
    var_t = se_gt ** 2 / b_et ** 2 + b_gt ** 2 * se_et ** 2 / b_et ** 4

    inst = []
    for m in merged[1:]:
        pos = m[0]
        if m[7] >= 1.5654e-3:                     # p_eQTL threshold
            continue
        r2v = r2.get(pos, np.nan)
        if np.isnan(r2v) or r2v < 0.05 or r2v > 0.9:
            continue
        inst.append(m)
    # LD prune (Zhu 2016 HEIDI): drop one of each pair with r2 >= 0.9
    pw = {}
    with open(PAIRWISE_LD, encoding="utf-8") as f:
        f.readline()
        for line in f:
            q = line.rstrip("\n").split("\t")
            pw[(q[0], q[2])] = float(q[4])
            pw[(q[2], q[0])] = float(q[4])
    pruned = []
    for m in inst:
        if all(pw.get((m[1], k[1]), 0.0) < 0.9 for k in pruned):
            pruned.append(m)
    inst = pruned

    if len(inst) < 3:
        print("HEIDI skipped: < 3 instruments after pruning")
        return None

    rows, T = [], 0.0
    for m in inst:
        pos = m[0]
        b_ei, se_ei = m[4], m[5]
        b_gi, se_gi = m[8], m[9]
        bhat_i = b_gi / b_ei
        r = rs.get(pos, np.nan)
        var_i = se_gi ** 2 / b_ei ** 2 + b_gi ** 2 * se_ei ** 2 / b_ei ** 4
        cov = r * se_gi * se_gt / (b_ei * b_et) + r * b_gi * b_gt * se_ei * se_et / (b_ei ** 2 * b_et ** 2)
        var_d = var_i + var_t - 2 * cov
        d = bhat_i - bhat_t
        T += d * d / var_d
        rows.append((m[1], m[4], m[5], m[8], m[9], r2.get(pos), r, d, var_d))
    m = len(inst)
    p_heidi = chi2.sf(T, m)
    print(f"\n=== HEIDI heterogeneity test ===")
    print(f"instruments m={m}  T_HEIDI={T:.3f}  p_HEIDI={p_heidi:.3g}")
    print(f"{'rsid':>14} {'b_eQTL':>9} {'se_eQTL':>9} {'b_GWAS':>9} {'se_GWAS':>9} {'r2_top':>7} {'r_top':>7} {'d_i':>8} {'var_d':>8}")
    for r_ in rows:
        print(f"{r_[0]:>14} {r_[1]:>9.4g} {r_[2]:>9.4g} {r_[3]:>9.4g} {r_[4]:>9.4g} "
              f"{r_[5]:>7.3f} {r_[6]:>7.3f} {r_[7]:>8.3f} {r_[8]:>8.4f}")
    return p_heidi


def main():
    eqtl = load_eqtl()
    print(f"eQTL SNPs: {len(eqtl)}")
    bbj = load_bbj()
    merged = merge(eqtl, bbj)
    print(f"merged (eQTL x GWAS, harmonised): {len(merged)}")
    if not merged:
        sys.exit("no overlap")

    top_pos = merged[0][0]
    top = eqtl[top_pos]
    print(f"top cis-eQTL: {top['rsid']} pos={top_pos} b_eQTL={top['b_eqtl']:.4g} "
          f"se={top['se_eqtl']:.4g} p={top['p_eqtl']:.3g}")

    positions = [m[0] for m in merged]
    r2, rs = ld_corr(top_pos, eqtl, positions)

    # ---- SMR estimate (delta method) ----
    # top row of merged (sorted by eQTL p) = top cis-eQTL
    _, _, _, _, b_e, se_e, _, p_e, b_g, se_g, p_g = merged[0]
    b_smr = b_g / b_e
    se_smr = np.sqrt((se_g / b_e) ** 2 + (b_g * se_e / b_e ** 2) ** 2)
    z = b_smr / se_smr
    from scipy.stats import norm
    p_smr = 2 * norm.sf(abs(z))

    # ---- HEIDI heterogeneity test ----
    p_heidi = heidi(merged, r2, rs)

    # ---- write table ----
    with open(OUT_TSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["POS", "rsid", "REF", "ALT", "b_eQTL", "se_eQTL", "maf",
                    "p_eQTL", "b_GWAS", "se_GWAS", "p_GWAS", "LD_r2_top", "LD_r_top"])
        for m in merged:
            w.writerow(list(m) + [r2.get(m[0], np.nan), rs.get(m[0], np.nan)])

    print(f"\n=== SERPING1 eQTL -> CRC (SMR) ===")
    print(f"top cis-eQTL : {top['rsid']}  b_eQTL={b_e:.4g}  se={se_e:.4g}  p={p_e:.3g}")
    print(f"  GWAS       : b_GWAS={b_g:.4g}  se={se_g:.4g}  p_GWAS={p_g:.3g}")
    print(f"  b_SMR      = {b_smr:.4g}  se={se_smr:.4g}  p_SMR={p_smr:.3g}")
    print(f"  p_HEIDI    = {p_heidi:.3g}" if p_heidi is not None else "  p_HEIDI    = skipped")
    print(f"  n merged   = {len(merged)}")

    # ---- plot ----
    plot(merged, r2, b_smr, p_smr, top, p_heidi)


def plot(merged, r2, b_smr, p_smr, top, p_heidi=None):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D

    b_eqtl = np.array([m[4] for m in merged])
    se_eqtl = np.array([m[5] for m in merged])
    b_gwas = np.array([m[8] for m in merged])
    se_gwas = np.array([m[9] for m in merged])
    rr = np.array([r2.get(m[0], np.nan) for m in merged])
    top_mask = np.zeros(len(merged), bool); top_mask[0] = True
    cis = ~top_mask
    ok = cis & ~np.isnan(rr)

    cmap = LinearSegmentedColormap.from_list("ld", ["#2b6cb0", "#000000"], N=256)
    fig, ax = plt.subplots(figsize=(6.6, 5.0))

    # faint error bars on all cis SNPs
    ax.errorbar(b_eqtl[ok], b_gwas[ok],
                xerr=se_eqtl[ok], yerr=se_gwas[ok],
                fmt="none", ecolor="0.7", elinewidth=0.4, capsize=0, zorder=1, alpha=0.5)

    sc = ax.scatter(b_eqtl[ok], b_gwas[ok], c=rr[ok], cmap=cmap, vmin=0, vmax=1,
                    s=22, edgecolors="none", zorder=3)

    # top cis-eQTL: red triangle + error bars
    ax.scatter(b_eqtl[top_mask], b_gwas[top_mask], marker="^", s=110,
               facecolor="red", edgecolor="red", zorder=5)
    ax.errorbar(b_eqtl[top_mask][0], b_gwas[top_mask][0],
                xerr=merged[0][5], yerr=merged[0][9],
                fmt="none", ecolor="red", elinewidth=1.3, capsize=0, zorder=5)

    # SMR line
    xs = np.array([ax.get_xlim()[0], ax.get_xlim()[1]])
    ax.plot(xs, b_smr * xs, ls="--", lw=1.5, color="#e08a00", zorder=2)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlabel("eQTL effect sizes  (SERPING1, whole blood)")
    ax.set_ylabel("GWAS effect sizes  (CRC, BBJ)")
    ax.axhline(0, color="0.85", lw=0.8, zorder=0)
    ax.axvline(0, color="0.85", lw=0.8, zorder=0)

    ax.set_title("SERPING1  ($\\it{eQTL \\rightarrow CRC}$)", loc="center")
    heidi_txt = f"p_HEIDI = {p_heidi:.2g}\n" if p_heidi is not None else ""
    ax.text(0.97, 0.97,
            f"b_SMR = {b_smr:.3f}\np_SMR = {p_smr:.2g}\n{heidi_txt}n = {len(merged)}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8)

    handles = [
        Line2D([], [], marker="^", ls="none", mfc="red", mec="red", ms=9, label="top cis-eQTL"),
        Line2D([], [], marker="o", ls="none", mfc="#2b6cb0", mec="#2b6cb0", ms=6, label="cis-eQTL"),
    ]
    ax.legend(handles=handles, frameon=False, loc="upper left")

    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("LD $r^2$ with top cis-eQTL")
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0])

    fig.tight_layout()
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=300)
    print("saved", OUT_PNG)


if __name__ == "__main__":
    main()
