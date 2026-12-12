"""
SMR effect plot for SERPING1 (eQTL) -> CRC (publication, EJE 174 mm).

x = eQTL effect sizes (whole-blood, JCTF), y = CRC GWAS effect sizes (BBJ),
points coloured by LD r^2 with the top cis-eQTL. Red triangle = top cis-eQTL;
orange dashed line = SMR estimate b_SMR = b_GWAS / b_eQTL.

Reads the harmonised table serping1_smr_locus.tsv (no pipeline re-run), and
recomputes b_SMR / p_SMR / p_HEIDI from the data. Single panel (no panel letter).
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from scipy.stats import norm, chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_style as ps

BLUE = "#0072B2"          # eQTL / LD gradient (Okabe-Ito blue)
VERMILION = "#D55E00"     # top cis-eQTL highlight (Okabe-Ito vermilion)

ROOT = Path(__file__).resolve().parent.parent.parent
TSV = ROOT / "03_Analysis/data/serping1_smr_locus.tsv"
OUT = "serping1_smr_effect_plot"

P_EQTL_HEIDI = 1.5654e-3
LD_LO, LD_HI = 0.05, 0.9
PAIRWISE_LD = ROOT / "03_Analysis/data/serping1_smr_pairwise_ld.tsv"


def load():
    rows = []
    with open(TSV, encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            rows.append({
                "rsid": p[ix["rsid"]], "b_eqtl": float(p[ix["b_eQTL"]]),
                "se_eqtl": float(p[ix["se_eQTL"]]), "p_eqtl": float(p[ix["p_eQTL"]]),
                "b_gwas": float(p[ix["b_GWAS"]]), "se_gwas": float(p[ix["se_GWAS"]]),
                "p_gwas": float(p[ix["p_GWAS"]]),
                "r2": float(p[ix["LD_r2_top"]]), "r": float(p[ix["LD_r_top"]]),
            })
    rows.sort(key=lambda r: r["p_eqtl"])
    return rows


def load_pairwise_ld():
    d = {}
    with open(PAIRWISE_LD, encoding="utf-8") as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            d[(p[0], p[2])] = float(p[4])
            d[(p[2], p[0])] = float(p[4])
    return d


def smr_heidi(rows, pwld):
    top = rows[0]
    b_et, se_et = top["b_eqtl"], top["se_eqtl"]
    b_gt, se_gt = top["b_gwas"], top["se_gwas"]
    b_smr = b_gt / b_et
    se_smr = np.sqrt((se_gt / b_et) ** 2 + (b_gt * se_et / b_et ** 2) ** 2)
    p_smr = 2 * norm.sf(abs(b_smr / se_smr))

    bhat_t = b_smr
    var_t = se_gt ** 2 / b_et ** 2 + b_gt ** 2 * se_et ** 2 / b_et ** 4
    cand = [r for r in rows[1:]
            if r["p_eqtl"] < P_EQTL_HEIDI and LD_LO < r["r2"] < LD_HI]
    # LD prune (Zhu 2016 HEIDI): drop one of each pair with r2 >= 0.9
    inst = []
    for r in cand:
        if all(pwld.get((r["rsid"], k["rsid"]), 0.0) < 0.9 for k in inst):
            inst.append(r)
    T = 0.0
    for r in inst:
        b_ei, se_ei = r["b_eqtl"], r["se_eqtl"]
        b_gi, se_gi = r["b_gwas"], r["se_gwas"]
        bhat_i = b_gi / b_ei
        var_i = se_gi ** 2 / b_ei ** 2 + b_gi ** 2 * se_ei ** 2 / b_ei ** 4
        cov = r["r"] * se_gi * se_gt / (b_ei * b_et) + r["r"] * b_gi * b_gt * se_ei * se_et / (b_ei ** 2 * b_et ** 2)
        d = bhat_i - bhat_t
        T += d * d / (var_i + var_t - 2 * cov)
    p_heidi = chi2.sf(T, len(inst)) if len(inst) >= 3 else None
    return dict(b_smr=b_smr, se_smr=se_smr, p_smr=p_smr, p_heidi=p_heidi,
                n=len(rows), m=len(inst), top=top)


def main():
    rows = load()
    st = smr_heidi(rows, load_pairwise_ld())
    top = st["top"]
    print(f"top cis-eQTL {top['rsid']}: b_eQTL={top['b_eqtl']:.4g}  b_GWAS={top['b_gwas']:.4g}")
    print(f"b_SMR={st['b_smr']:.4g}  se={st['se_smr']:.4g}  p_SMR={st['p_smr']:.3g}")
    print(f"p_HEIDI={st['p_heidi']:.3g}  (m={st['m']})" if st['p_heidi'] else "p_HEIDI skipped")

    b_eqtl = np.array([r["b_eqtl"] for r in rows])
    b_gwas = np.array([r["b_gwas"] for r in rows])
    se_eqtl = np.array([r["se_eqtl"] for r in rows])
    se_gwas = np.array([r["se_gwas"] for r in rows])
    rr = np.array([r["r2"] for r in rows])
    top_mask = np.zeros(len(rows), bool); top_mask[0] = True
    cis = ~top_mask
    ok = cis & ~np.isnan(rr)

    cmap = LinearSegmentedColormap.from_list("ld", ["#bcd4ee", BLUE, "#0a1f3c"], N=256)
    mm = 1 / 25.4
    fig, ax = plt.subplots(figsize=(174 * mm, 120 * mm))

    ax.errorbar(b_eqtl[ok], b_gwas[ok], xerr=se_eqtl[ok], yerr=se_gwas[ok],
                fmt="none", ecolor="0.78", elinewidth=0.4, capsize=0, zorder=1, alpha=0.6)
    sc = ax.scatter(b_eqtl[ok], b_gwas[ok], c=rr[ok], cmap=cmap, vmin=0, vmax=1,
                    s=18, edgecolors="none", zorder=3)

    ax.scatter(b_eqtl[top_mask], b_gwas[top_mask], marker="^", s=90,
               facecolor=VERMILION, edgecolor="#222222", lw=0.7, zorder=5)
    ax.errorbar(b_eqtl[top_mask][0], b_gwas[top_mask][0],
                xerr=se_eqtl[top_mask][0], yerr=se_gwas[top_mask][0],
                fmt="none", ecolor=VERMILION, elinewidth=1.1, capsize=0, zorder=5)

    xs = np.array([np.nanmin(b_eqtl), np.nanmax(b_eqtl)])
    ax.plot(xs, st["b_smr"] * xs, ls="--", lw=1.4, color=ps.C["hl"], zorder=2)

    ax.axhline(0, color=ps.C["grid"], lw=0.8, zorder=0)
    ax.axvline(0, color=ps.C["grid"], lw=0.8, zorder=0)
    ax.set_xlabel("eQTL effect sizes  (SERPING1, whole blood)")
    ax.set_ylabel("GWAS effect sizes  (CRC, BBJ)")

    heidi_txt = f"p_HEIDI = {st['p_heidi']:.3g}\n" if st["p_heidi"] is not None else ""
    ax.text(0.97, 0.97,
            f"b_SMR = {st['b_smr']:.3f}\np_SMR = {st['p_smr']:.3g}\n{heidi_txt}n = {st['n']}",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5)

    ax.legend(handles=[
        Line2D([], [], marker="^", ls="none", mfc=VERMILION, mec="#222222", ms=8,
               label="top cis-eQTL"),
        Line2D([], [], marker="o", ls="none", mfc=BLUE, mec=BLUE, ms=6,
               label="cis-eQTL"),
    ], frameon=False, loc="upper left", fontsize=7.5)

    cb = fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.03)
    cb.set_label("LD $r^2$ with top cis-eQTL", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0])

    ps.save(fig, OUT)
    print("saved", OUT)


if __name__ == "__main__":
    main()
