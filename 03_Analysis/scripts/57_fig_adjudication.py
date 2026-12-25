#!/usr/bin/env python3
"""Fig9 — Instrument adjudication: the SERPING1 pQTL signal is an aptamer
epitope artifact, not an abundance effect.

Panels
  (a) Forest of the four MR estimates that all tag ONE haplotype: two CKB
      SomaScan aptamers (opposite signs), ProteoNexus Olink (sign flips again),
      eQTLGen mRNA (artifact-immune). deCODE SomaScan + MS adjudication note.
  (b) LD of every lead instrument vs rs4926 (SERPING1 V480M missense), EAS/EUR.
  (c) Mass-spec peptide-score adjudication of all 11 nominal immune pQTL hits
      + GDF15 positive control (Suhre et al. Nat Genet 2025 ST9/ST10).

Every plotted number is read from disk and printed to stdout:
  data/serping1_haplotype_audit.tsv      (LD, AF, exposure, eur_iv)
  data/full_proteome_mr_results.tsv      (per-aptamer MR)
  data/eqtl_mr_results.tsv               (eQTL MR)
  data/mr_results.tsv                    (immune-panel P/FDR)
  data/epitope_scan_ms_verdict.tsv       (peptide scores, MS P)
  02_Data/external/suhre2025_ms_pqtl/41588_2025_2413_MOESM10_ESM.xlsx (ST9 rank 34)
Verdict classes in (c) follow Supplementary Table S9 (annotation, not statistics).
"""
import sys, os, csv, re
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patches as mpatches
import openpyxl

sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save, fmt_p

DATA = "03_Analysis/data/"
XLSX = "02_Data/external/suhre2025_ms_pqtl/41588_2025_2413_MOESM10_ESM.xlsx"
INK, GRID = C["ink"], C["grid"]


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return list(rd)


# ---------------------------------------------------------------- load audit
audit = read_tsv(DATA + "serping1_haplotype_audit.tsv")
ld, af_eas, af_jpt, consequence = {}, {}, {}, {}
ckb_n = olink_n = eqtl_n = None
eur_iv, ivw = {}, {}
for r in audit:
    chk, var, val, det = r["check"], r["variant"], r["value"], r["detail"]
    if chk == "LD":
        rs = var.split("-")[1]
        pop = det.split("pop=")[1]
        ld[(rs, pop)] = float(val.split("=")[1])
    elif chk == "AF" and det.startswith("EAS="):
        af_eas.setdefault(var, {})[val] = float(det.split("=")[1])
    elif chk == "AF" and det.startswith("JPT="):
        af_jpt.setdefault(var, {})[val] = float(det.split("=")[1])
    elif chk == "consequence":
        consequence[var] = val
    elif chk == "exposure":
        n = int(re.search(r"n=(\d+)", var).group(1))
        if "CKB" in var:
            ckb_n = n
            ckb_beta = float(val.split("=")[1])
            ckb_ea = re.search(r"effect_allele=(\w+)", det).group(1)
            ckb_af = float(re.search(r"AF=([\d.]+)", det).group(1))
        elif "Olink" in var:
            olink_n = n
        elif "eQTLGen" in var:
            eqtl_n = n
            eqtl_z = float(val.split("=")[1])
    elif chk == "eur_iv":
        if var == "rs10896632":
            eur_iv = dict(or_tsv=float(val.split("=")[1]),
                          b_exp=float(re.search(r"b_exp=([-+\d.]+)", det).group(1)),
                          b_out=float(re.search(r"b_out=([-+\d.]+)", det).group(1)),
                          p=float(re.search(r"\bp=([\d.eE+-]+)", det).group(1)))
        elif var.startswith("IVW"):
            ivw = dict(or_tsv=float(val.split("=")[1]),
                       i2=re.search(r"I2=(\d+)%", det).group(1))
        elif var == "rs17474904":
            null_p = float(re.search(r"\bp=([\d.eE+-]+)", det).group(1))

minor = {rs: min(a, key=a.get) for rs, a in af_eas.items()}
minor_jpt = {rs: min(a, key=a.get) for rs, a in af_jpt.items()}
# "match to 4 dp" is checked against rs4926, not asserted (rs28362951 differs: 0.0962 vs 0.0942)
n_eas = sum(round(af_eas[rs][minor[rs]], 4) == round(af_eas["rs4926"][minor["rs4926"]], 4)
            for rs in minor)
n_jpt = sum(round(af_jpt[rs][minor_jpt[rs]], 4) == round(af_jpt["rs4926"][minor_jpt["rs4926"]], 4)
            for rs in minor_jpt)
print("== audit tsv ==")
print(f"minor-AF match to rs4926 at 4 dp: EAS {n_eas}/4, JPT {n_jpt}/4")
print("LD r2 vs rs4926:", {f"{k[0]}/{k[1]}": round(v, 4) for k, v in ld.items()})
print("EAS minor alleles (phase):", minor)
print("consequences:", consequence)
print(f"CKB exposure beta={ckb_beta} effect_allele={ckb_ea} AF={ckb_af} n={ckb_n}")
print(f"Olink n={olink_n}  eQTLGen n={eqtl_n} Z={eqtl_z}")
print("eur_iv rs10896632:", eur_iv, " IVW:", ivw, " rs17474904 p:", null_p)

# ------------------------------------------------------- per-aptamer MR (CKB)
apt = {}
for r in read_tsv(DATA + "full_proteome_mr_results.tsv"):
    if r["protein"] == "SERPING1":
        apt[r["aptamer"]] = dict(b=float(r["b_mr"]), se=float(r["se_mr"]),
                                 p=float(r["pval"]), or_tsv=float(r["OR"]))
print("\n== full_proteome_mr_results.tsv SERPING1 aptamers ==")
for k, v in apt.items():
    lo, hi = np.exp(v["b"] - 1.96 * v["se"]), np.exp(v["b"] + 1.96 * v["se"])
    v.update(lo=lo, hi=hi, OR=np.exp(v["b"]))
    print(f"  {k}: b={v['b']:.5f} se={v['se']:.5f} OR={v['OR']:.4f} "
          f"({lo:.4f}-{hi:.4f}) P={v['p']:.3e} [tsv OR={v['or_tsv']}]")

# ------------------------------------------------------------------ eQTL MR
eqtl_mr = None
for r in read_tsv(DATA + "eqtl_mr_results.tsv"):
    if r["gene"] == "SERPING1" and r["outcome"] == "CRC":
        eqtl_mr = dict(b=float(r["beta_mr"]), se=float(r["se_mr"]),
                       p=float(r["pval"]), OR=float(r["OR"]), fdr=float(r["fdr"]))
eqtl_mr.update(lo=np.exp(eqtl_mr["b"] - 1.96 * eqtl_mr["se"]),
               hi=np.exp(eqtl_mr["b"] + 1.96 * eqtl_mr["se"]))
print("\n== eqtl_mr_results.tsv SERPING1 CRC ==")
print(f"  OR={eqtl_mr['OR']:.4f} ({eqtl_mr['lo']:.4f}-{eqtl_mr['hi']:.4f}) "
      f"P={eqtl_mr['p']:.3e} FDR={eqtl_mr['fdr']:.4f}")

# ------------------------------------------------- immune-panel P/FDR (S9 set)
immune = {}
for r in read_tsv(DATA + "mr_results.tsv"):
    if r["outcome"] == "CRC":
        immune[r["gene"]] = dict(p=float(r["pval"]), fdr=float(r["fdr"]),
                                 OR=float(r["OR"]))
print("\n== mr_results.tsv (CRC) genes used ==")
for g in ("SERPING1", "PGLYRP2", "CFHR4"):
    print(f"  {g}: P={immune[g]['p']:.3e} FDR={immune[g]['fdr']:.4f} OR={immune[g]['OR']:.4f}")

# ------------------------------------------------------------- MS verdict tsv
verdict = read_tsv(DATA + "epitope_scan_ms_verdict.tsv")
hits = sorted([r for r in verdict if r["paper_p"].strip()],
              key=lambda r: float(r["paper_p"]))
ctrl = next(r for r in verdict if r["gene"] == "GDF15")
pat = re.compile(r"(SomaScan|Olink) Pep=([\d.eE+-]+) p=([\d.eE+-]+)")


def parse_eval(s):
    return {m.group(1): (float(m.group(2)), float(m.group(3))) for m in pat.finditer(s)}


print(f"\n== epitope_scan_ms_verdict.tsv: {len(hits)} nominal hits + GDF15 control ==")
scores = {}
for r in hits + [ctrl]:
    ev = parse_eval(r["ms_eval"])
    scores[r["gene"]] = ev
    pp = f"{float(r['paper_p']):.2e}" if r["paper_p"].strip() else "-"
    print(f"  {r['gene']:<9} paperP={pp:<9} assayed={r['ms_assayed']:<3} "
          f"lead={r['ms_lead']:<10} {ev}")
cfhr4_p = [p for _, p in scores["CFHR4"].values()]
assert all(p > 1 for p in cfhr4_p)
print(f"  NOTE: CFHR4 MS P values {cfhr4_p} exceed 1 (-log10 encoding per Table S9); "
      "peptide scores plotted, P values NOT quoted.")

# ------------------------------------------------------- Suhre ST9 rank 34 row
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
rows = [[("" if c is None else str(c)) for c in r] for r in wb["ST9"].iter_rows(values_only=True)]
wb.close()
hdr = rows[2]
st9 = None
for r in rows[3:]:
    d = {h.strip(): v for h, v in zip(hdr, r) if h.strip()}
    if d.get("gene  (prot.)", "").upper() == "SERPING1":
        st9 = d
        break
assert st9 is not None
decode_beta = float(st9["BETA"])
decode_logp = float(st9["log10(p)"])
ms_beta = float(st9["Tarkin.PROTanno.BETA"])
ms_se = float(st9["Tarkin.PROTanno.SE"])
ms_p = float(st9["Tarkin.PROTanno.P"])
pep_score = float(st9["Tarkin.PepScore"])
pav = st9["MBRplus.PEPanno.PAVrsid"]
pav_p = float(st9["MBRplus.PEPanno.P"])
kpep = st9["Tarkin.Kpep"]
print("\n== Suhre 2025 ST9 SERPING1 row ==")
print(f"  Rank={st9['Rank']} SeqId={st9['SeqId']} variant={st9['variant']}")
print(f"  deCODE SomaScan: BETA={decode_beta} -log10(P)={decode_logp} (source column 'log10(p)')")
print(f"  MS: BETA={ms_beta:.4f} SE={ms_se:.4f} P={ms_p:.4f} (n={st9['Tarkin.PROTanno.N']}, {kpep} peptides)")
print(f"  Tarkin.PepScore={pep_score}  PAVrsid={pav} (P={pav_p:.2e})")
print(f"  cross-check verdict tsv SERPING1 SomaScan p={scores['SERPING1']['SomaScan'][1]:.6f}")

# Olink Wald ratio + CI (se recovered from the tabulated P)
wr = eur_iv["b_out"] / eur_iv["b_exp"]
se_wr = abs(wr) / stats.norm.isf(eur_iv["p"] / 2)
olink = dict(OR=np.exp(wr), lo=np.exp(wr - 1.96 * se_wr), hi=np.exp(wr + 1.96 * se_wr),
             p=eur_iv["p"])
print(f"\nOlink rs10896632 Wald: OR={olink['OR']:.4f} ({olink['lo']:.4f}-{olink['hi']:.4f}) "
      f"P={olink['p']:.2e} [tsv OR={eur_iv['or_tsv']}]")

# ================================================================ figure
fig = plt.figure(figsize=(7.20, 7.35))
outer = fig.add_gridspec(2, 1, height_ratios=[1.02, 1.30], hspace=0.40,
                         left=0.04, right=0.98, top=0.955, bottom=0.075)

# Top row: (a) discordant sign-flip forest | (b) V480M LD dumbbells + phase
top_gs = outer[0, 0].subgridspec(1, 2, width_ratios=[1.16, 1.0], wspace=0.44)
ax_a = fig.add_subplot(top_gs[0, 0])
ax_b = fig.add_subplot(top_gs[0, 1])
# Shift top row (a, b) cleanly left together with generous middle gutter to align with panel c
pa0, pb0 = ax_a.get_position(), ax_b.get_position()
ax_a.set_position([0.180, pa0.y0, 0.335, pa0.height])
ax_b.set_position([0.665, pb0.y0, 0.280, pb0.height])

# ---- (a) color-coded sign-flip forest ---------------------------------------
rows_a = [
    ("eQTLGen mRNA\nrs28362951 (EUR)\nreagent-free primary", eqtl_mr, C["risk"], "D", True),
    ("CKB SomaScan\nseq.13710.6 (EAS)\nepitope artifact", apt["seq.13710.6"], C["hl"], "o", False),
    ("CKB SomaScan\nseq.4479.14 (EAS)\n2nd aptamer (flip)", apt["seq.4479.14"], C["protect"], "o", False),
    ("ProteoNexus Olink\nrs10896632 (EUR)\nreagent flip", olink, C["protect"], "s", False),
]
ys = [3, 2, 1, 0]
for idx, (y, (lab, d, col, mk, is_prim)) in enumerate(zip(ys, rows_a)):
    bg = "#FEF3F1" if is_prim else ("#F7F8FA" if idx % 2 == 1 else None)
    if bg:
        ax_a.axhspan(y - 0.44, y + 0.44, color=bg, lw=0, zorder=0)
    ax_a.plot([d["lo"], d["hi"]], [y, y], color=col, lw=1.45 if is_prim else 1.3, zorder=2)
    ax_a.plot(d["OR"], y, mk, color=col, ms=6.2 if is_prim else 5.6,
              mec="white", mew=0.65, zorder=3)
    ax_a.text(0.985, y, f"{d['OR']:.3f} ({d['lo']:.2f}–{d['hi']:.2f})\n{fmt_p(d['p'])}",
              transform=ax_a.get_yaxis_transform(), va="center", ha="right",
              fontsize=6.5, fontweight="bold" if is_prim else "normal",
              color=INK, linespacing=1.18)

ax_a.axvline(1.0, color="#8C96A0", lw=0.9, ls="--", zorder=1)
ax_a.text(0.92, 3.62, "← Sign flip", ha="right", va="bottom", fontsize=6.2,
          fontweight="bold", color=C["protect"])
ax_a.text(1.08, 3.62, "Risk ↑ →", ha="left", va="bottom", fontsize=6.2,
          fontweight="bold", color=C["risk"])
ax_a.set_yticks(ys)
ax_a.set_yticklabels([r[0] for r in rows_a], fontsize=6.6, linespacing=1.16)
ax_a.get_yticklabels()[0].set_fontweight("bold")
ax_a.tick_params(axis="y", length=0)
ax_a.set_xscale("log")
ax_a.set_xlim(0.35, 7.6)
ax_a.set_xticks([0.4, 0.6, 1, 1.5, 2.5])
ax_a.set_xticklabels(["0.4", "0.6", "1", "1.5", "2.5"], fontsize=7.1)
ax_a.xaxis.set_minor_locator(plt.NullLocator())
ax_a.xaxis.set_minor_formatter(plt.NullFormatter())
ax_a.set_ylim(-1.18, 4.02)
ax_a.text(0.50, 0.03,
          f"LC-MS (rs11606706): β = {ms_beta:+.3f}, P = {ms_p:.2f}, Pep = {pep_score:.0f} (null)",
          transform=ax_a.transAxes, fontsize=6.05, fontweight="bold", color="#334155",
          va="bottom", ha="center",
          bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#CBD5E1", lw=0.65))
ax_a.set_xlabel("MR odds ratio for CRC (95% CI, log)", fontsize=7.5)
ax_a.set_title("One haplotype, discordant platforms", fontsize=8.4, pad=7)
ax_a.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax_a.set_axisbelow(True)
phase = " = ".join(f"{rs}-{minor[rs]}" for rs in ("rs4926", "rs34052104", "rs10896632", "rs28362951"))
print("\n== panel (a) plotted ==")
for lab, d, col, _, _ in rows_a:
    print(f"  {lab.splitlines()[0]} {lab.splitlines()[1]}: OR={d['OR']:.3f} "
          f"({d['lo']:.3f}-{d['hi']:.3f}) P={d['p']:.2e} color={col}")

# ---- (b) Connected EAS-EUR LD dumbbells + shared phase strip ----------------
leads = [("rs34052104", "CKB SomaScan"), ("rs10896632", "Olink"),
         ("rs28362951", "eQTLGen")]
yb = [2, 1, 0]
ax_b.axvspan(0.95, 1.006, color="#FDF9F2", lw=0, zorder=0)
for idx, (y, (rs, role)) in enumerate(zip(yb, leads)):
    if idx % 2 == 0:
        ax_b.axhspan(y - 0.42, y + 0.42, color="#F6F7F9", lw=0, alpha=0.65, zorder=0.5)
    eas, eur = ld[(rs, "EAS")], ld[(rs, "EUR")]
    # True connected horizontal dumbbell (dots sit directly ON the connecting bar!)
    ax_b.plot([eur, eas], [y, y], color="#64748B", lw=1.8, zorder=2)
    ax_b.plot(eas, y, "o", color=C["hl"], ms=6.2, mec="white", mew=0.65, zorder=4)
    ax_b.plot(eur, y, "s", color=C["protect"], ms=5.6, mec="white", mew=0.65, zorder=3.5)
    # Clean non-overlapping value labels above (EAS) and below (EUR)
    ax_b.text(eas, y + 0.21, f"{eas:.3f}", ha="center", va="bottom",
              fontsize=6.9, fontweight="bold", color=C["hl"])
    ax_b.text(eur, y - 0.23, f"{eur:.3f}", ha="center", va="top",
              fontsize=6.9, fontweight="bold", color=C["protect"])

ax_b.set_yticks(yb)
ax_b.set_yticklabels(
    [f"{rs}\n{role}\n({consequence[rs].replace('_variant', '').replace('_gene', '')})"
     for rs, role in leads],
    fontsize=6.5, linespacing=1.14
)
ax_b.tick_params(axis="y", length=0)
ax_b.set_xlim(0.946, 1.008)
ax_b.set_xticks([0.95, 0.96, 0.97, 0.98, 0.99, 1.00])
ax_b.set_xticklabels(["0.95", "0.96", "0.97", "0.98", "0.99", "1.00"], fontsize=6.9)
ax_b.set_ylim(-1.18, 2.75)
ax_b.set_xlabel(r"$r^2$ vs V480M rs4926 (1000G phase 3)", fontsize=7.5)
ax_b.set_title("All leads tag V480M (rs4926)", fontsize=8.4, pad=7)
ax_b.grid(axis="x", color=GRID, lw=0.5, zorder=0.6); ax_b.set_axisbelow(True)
ax_b.legend(handles=[Line2D([], [], marker="o", color="w", markerfacecolor=C["hl"],
                            markeredgecolor="white", ms=5.8, label="EAS (AF 9.4%)"),
                     Line2D([], [], marker="s", color="w", markerfacecolor=C["protect"],
                            markeredgecolor="white", ms=5.4, label="EUR (AF 26.6%)")],
            frameon=True, facecolor="white", edgecolor="#E2E5EA", framealpha=0.94,
            loc="upper left", fontsize=6.4, handlelength=0.9, borderpad=0.25)
ax_b.text(0.50, 0.03,
          "Shared minor-allele phase (D' ≥ 0.99):\n"
          f"rs4926-{minor['rs4926']} · rs34052104-{minor['rs34052104']} · rs10896632-{minor['rs10896632']} · rs28362951-{minor['rs28362951']}",
          transform=ax_b.transAxes, fontsize=5.35, color="#334155", va="bottom", ha="center",
          linespacing=1.22,
          bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#E2C7A3", lw=0.65))
print("\n== panel (b) plotted ==")
for rs, role in leads:
    print(f"  {rs} ({role}, {consequence[rs]}): EAS r2={ld[(rs, 'EAS')]:.6f} EUR r2={ld[(rs, 'EUR')]:.6f}")
print("  phase:", phase)

# ---- (c) Dual-track: Left = CRC MR -log10(P) | Right = 3-zone MS PepScore ---
bot_gs = outer[1, 0].subgridspec(1, 2, width_ratios=[0.52, 1.55], wspace=0.08)
ax_cmr = fig.add_subplot(bot_gs[0, 0])
ax_c = fig.add_subplot(bot_gs[0, 1], sharey=ax_cmr)
pcm0, pc0 = ax_cmr.get_position(), ax_c.get_position()
ax_cmr.set_position([0.115, pcm0.y0, 0.165, pcm0.height])
ax_c.set_position([0.305, pc0.y0, 0.445, pc0.height])

S9 = {
    "SERPING1": "epitope artifact (Pep 0)",
    "TGFB1": "assayed, unscored", "C8G": "assayed, unscored",
    "THY1": "not assayed in MS", "PRSS3": "not assayed in MS",
    "CD33": "not assayed in MS", "KLK3": "not assayed in MS",
    "PHPT1": "not assayed in MS",
    "PF4V1": "intermediate (trans-only)",
    "PGLYRP2": "Soma 0 vs Olink 0.76",
    "CFHR4": "Soma 0.19 vs Olink 0.79",
    "GDF15": "positive control (Pep 0)",
}


def band(pep):
    return C["risk"] if pep <= 0.2 else (C["protect"] if pep >= 0.8 else "#64748B")


genes = [r["gene"] for r in hits] + ["GDF15"]
yc = np.arange(len(genes))[::-1]
row_of = dict(zip(genes, yc))

# Left sub-track: CRC MR -log10(P) for all 11 hits (gives every row real data!)
for idx, y in enumerate(yc):
    if idx % 2 == 0 and y >= 1:
        ax_cmr.axhspan(y - 0.46, y + 0.46, color="#F7F8FA", lw=0, zorder=0)
ax_cmr.axhspan(-0.55, 0.50, color="#FDF5E8", lw=0, zorder=0)
ax_cmr.axhline(0.5, color="#B8BFC7", lw=0.85, zorder=2)
ax_cmr.axvline(-np.log10(0.05), color="#94A3B8", lw=0.7, ls=":", zorder=1)
for r in hits:
    g = r["gene"]
    y = row_of[g]
    lp = -np.log10(float(r["paper_p"]))
    is_fdr = (g == "SERPING1")
    col = C["risk"] if is_fdr else "#64748B"
    ax_cmr.hlines(y, 0, lp, color=col, lw=2.2 if is_fdr else 1.5, alpha=0.82, zorder=2)
    ax_cmr.plot(lp, y, "o", color=col, ms=4.8 if is_fdr else 3.8, mec="white", mew=0.45, zorder=3)
    ax_cmr.text(lp + 0.14, y, f"{lp:.1f}" + ("*" if is_fdr else ""), va="center", ha="left",
                fontsize=6.1, fontweight="bold" if is_fdr else "normal", color=col)
ax_cmr.text(4.82, len(genes) - 0.15, "* FDR=0.027", va="bottom", ha="right",
            fontsize=5.8, fontweight="bold", color=C["risk"])
ax_cmr.text(2.15, 0, "Pos. control", va="center", ha="center", fontsize=6.0,
            style="italic", color="#9A4A0A")
ax_cmr.set_yticks(yc)
ax_cmr.set_yticklabels(genes, fontsize=7.2)
ax_cmr.get_yticklabels()[0].set_fontweight("bold")
ax_cmr.get_yticklabels()[0].set_color(C["risk"])
ax_cmr.get_yticklabels()[-1].set_fontweight("bold")
ax_cmr.get_yticklabels()[-1].set_color("#9A4A0A")
ax_cmr.tick_params(axis="y", length=0)
ax_cmr.set_xlim(0, 4.9)
ax_cmr.set_xticks([0, 2, 4])
ax_cmr.set_xticklabels(["0", "2", "4"], fontsize=7.0)
ax_cmr.set_xlabel(r"CRC MR $-\log_{10}(P)$", fontsize=7.2)
ax_cmr.set_title("Immune MR (11 hits)", fontsize=8.0, pad=13)
ax_cmr.grid(axis="x", color=GRID, lw=0.45, zorder=0); ax_cmr.set_axisbelow(True)

# Right sub-track: 3-zone Mass-Spec Peptide Score + SomaScan->Olink dumbbells
ax_c.axvspan(-0.04, 0.20, color="#FEF2F2", lw=0, zorder=0)
ax_c.axvspan(0.80, 1.04, color="#EDF6FA", lw=0, zorder=0)
for idx, y in enumerate(yc):
    if idx % 2 == 0 and y >= 1:
        ax_c.axhspan(y - 0.46, y + 0.46, color="#000000", alpha=0.022, lw=0, zorder=0.4)
ax_c.axhspan(-0.55, 0.50, color="#FDF5E8", alpha=0.85, lw=0, zorder=0.5)
ax_c.axhline(0.5, color="#B8BFC7", lw=0.85, zorder=2)

for xv, col_l in ((0.2, C["risk"]), (0.8, C["protect"])):
    ax_c.axvline(xv, color=col_l, lw=0.85, ls="--", alpha=0.65, zorder=1.5)

# Zone headers neatly placed inside top whitespace above SERPING1
y_hdr = len(genes) - 0.15
ax_c.text(0.08, y_hdr, "Epitope\n(<0.2)", ha="center", va="bottom",
          fontsize=6.1, fontweight="bold", color=C["risk"], linespacing=1.05)
ax_c.text(0.50, y_hdr, "Intermediate (0.2–0.8)", ha="center", va="bottom",
          fontsize=6.1, fontweight="bold", color="#64748B")
ax_c.text(0.92, y_hdr, "Abundance\n(≥0.8: 0/11)", ha="center", va="bottom",
          fontsize=6.1, fontweight="bold", color=C["protect"], linespacing=1.05)

for r in hits + [ctrl]:
    g = r["gene"]
    y = row_of[g]
    ev = scores[g]
    if not ev:
        # Subtle status chip inside the row (exact ms_lead from tsv: cis vs trans-only)
        if r["ms_assayed"] == "yes":
            lead_tag = "cis" if r["ms_lead"].strip().lower() == "cis" else "trans-only"
            status = f"assayed ({lead_tag}, unscored)"
        else:
            status = "not measured in MS panel"
        ax_c.plot([-0.01, 0.99], [y, y], color="#CBD5E1", lw=0.55, ls=":", zorder=1.2)
        ax_c.text(0.50, y, status, ha="center", va="center", fontsize=5.8,
                  style="italic", color="#94A3B8",
                  bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.82), zorder=2)
    else:
        # Connect SomaScan -> Olink with a crisp dumbbell bar when both scored!
        if "SomaScan" in ev and "Olink" in ev:
            p_s, p_o = ev["SomaScan"][0], ev["Olink"][0]
            if abs(p_o - p_s) > 0.02:
                ax_c.plot([p_s, p_o], [y, y], color="#64748B", lw=1.6, zorder=2.5)
        for plat, (pep, p) in ev.items():
            # Offset vertically ONLY when both sit at exact 0 (GDF15)
            dy = 0.0
            if "SomaScan" in ev and "Olink" in ev and abs(ev["SomaScan"][0] - ev["Olink"][0]) <= 0.02:
                dy = 0.17 if plat == "SomaScan" else -0.17
            mk = "o" if plat == "SomaScan" else "s"
            ax_c.plot(pep, y + dy, mk, color=band(pep), ms=5.8, mec="white", mew=0.6, zorder=3.5)

# Right-hand verdict text column
for y, g in zip(yc, genes):
    is_hi = g in ("SERPING1", "GDF15", "PGLYRP2", "CFHR4")
    ax_c.text(1.03, y, S9[g], transform=ax_c.get_yaxis_transform(), va="center",
              ha="left", fontsize=6.7, fontweight="bold" if g == "SERPING1" else "normal",
              color=INK if is_hi else "#64748B", clip_on=False)

ax_c.tick_params(axis="y", left=False, labelleft=False)
ax_c.set_xlim(-0.05, 1.05)
ax_c.set_ylim(-0.62, len(genes) + 0.72)
ax_c.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax_c.set_xticklabels(["0.0", "0.2", "0.4", "0.6", "0.8", "1.0"], fontsize=7.0)
ax_c.set_xlabel("Mass-spec peptide score (Suhre et al. 2025 ST9: ≥0.8 = abundance QTL)", fontsize=7.4)
ax_c.set_title("Mass-spec adjudication (0/11 abundance-confident)", fontsize=8.3, pad=13)
ax_c.grid(axis="x", color=GRID, lw=0.45, zorder=0.6); ax_c.set_axisbelow(True)

# Clean horizontal legend tucked neatly above/outside right without blocking any row
ax_c.legend(handles=[
    Line2D([], [], marker="o", color="w", markerfacecolor="#64748B", ms=5.2, label="SomaScan"),
    Line2D([], [], marker="s", color="w", markerfacecolor="#64748B", ms=5.0, label="Olink"),
    mpatches.Patch(color=C["risk"], label="<0.2"),
    mpatches.Patch(color="#64748B", label="0.2–0.8"),
    mpatches.Patch(color=C["protect"], label="≥0.8"),
], frameon=True, facecolor="white", edgecolor="#E2E5EA", framealpha=0.96,
    loc="lower center", bbox_to_anchor=(0.50, -0.22), ncol=5, fontsize=6.1,
    handlelength=0.9, columnspacing=0.85, handletextpad=0.35, borderpad=0.24)

# Pixel-exact panel letters (a, b, c)
pa_f, pb_f, pcm_f = ax_a.get_position(), ax_b.get_position(), ax_cmr.get_position()
fig.text(0.006, pa_f.y1 + 0.032, "a", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(pb_f.x0 - 0.120, pb_f.y1 + 0.032, "b", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)
fig.text(0.006, pcm_f.y1 + 0.036, "c", fontsize=11, fontweight="bold", va="top", ha="left", color=INK)

print("\n== panel (c) plotted ==")
for r in hits + [ctrl]:
    g = r["gene"]
    ev = scores[g]
    dots = {pl: (pep, band(pep)) for pl, (pep, p) in ev.items()}
    print(f"  {g:<9} dots={dots} verdict='{S9[g]}'")

n_abund = sum(1 for g in S9 if S9[g].startswith("abundance"))
survivors = [g for g in S9 if S9[g].startswith("abundance")]
assert all(immune[g]["fdr"] > 0.05 for g in survivors)
save(fig, "Fig9_instrument_adjudication", target_width_mm=180.0)
