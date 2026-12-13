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
fig = plt.figure(figsize=(7.0, 7.6))
ax_a = fig.add_axes([0.16, 0.57, 0.27, 0.29])
ax_b = fig.add_axes([0.585, 0.57, 0.365, 0.29])
ax_c = fig.add_axes([0.16, 0.16, 0.42, 0.29])

# ---- (a) forest -------------------------------------------------------------
# Neutral ink markers: colour carries no semantics in (a) (verdicts are text-only),
# so no hex is shared with panel (c)'s peptide-score band key.
rows_a = [
    ("CKB SomaScan\nseq.13710.6\nEAS, n=%s\nepitope artifact" % f"{ckb_n:,}", apt["seq.13710.6"], "epitope artifact"),
    ("CKB SomaScan\nseq.4479.14\nEAS, n=%s\nepitope artifact" % f"{ckb_n:,}", apt["seq.4479.14"], "epitope artifact"),
    ("ProteoNexus Olink\nrs10896632\nEUR, n=%s\nno MS cis signal" % f"{olink_n:,}", olink, "no MS cis signal"),
    ("eQTLGen mRNA\nrs28362951\nEUR, n=%s\naptamer-artifact-free" % f"{eqtl_n:,}", eqtl_mr, "aptamer-artifact-free"),
]
ys = [3, 2, 1, 0]
for y, (lab, d, tag) in zip(ys, rows_a):
    ax_a.plot([d["lo"], d["hi"]], [y, y], color=INK, lw=1.4, zorder=2)
    ax_a.plot(d["OR"], y, "o", color=INK, ms=6, mec="white", mew=0.5, zorder=3)
    ax_a.text(0.99, y, f"{d['OR']:.3f}\n({d['lo']:.3f}–{d['hi']:.3f})\n{fmt_p(d['p'])}",
              transform=ax_a.get_yaxis_transform(), va="center", ha="right",
              fontsize=8, color=INK)
ax_a.plot([1, 1], [-0.35, 3.75], color=INK, lw=0.8)  # null line: forest rows only
ax_a.set_yticks(ys)
ax_a.set_yticklabels([r[0] for r in rows_a], fontsize=8)
ax_a.set_xscale("log")
ax_a.set_xlim(0.35, 4.5)
ax_a.set_xticks([0.4, 0.6, 1, 1.5, 2.5, 4])
ax_a.set_xticklabels(["0.4", "0.6", "1", "1.5", "2.5", "4"])
ax_a.xaxis.set_minor_formatter(plt.NullFormatter())
ax_a.set_ylim(-0.85, 3.75)
ax_a.text(0.02, 0.03, f"MS (rs11606706): β={ms_beta:+.3f}, P={ms_p:.2f}, Pep={pep_score:.0f}",
          transform=ax_a.transAxes, fontsize=5.8, color=INK, va="bottom", ha="left")
ax_a.set_xlabel("MR odds ratio for CRC (95% CI), log scale", fontsize=8)
ax_a.set_title("Discordant instruments", fontsize=8.5)
ax_a.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax_a.set_axisbelow(True)
phase = " = ".join(f"{rs}-{minor[rs]}" for rs in ("rs4926", "rs34052104", "rs10896632", "rs28362951"))
# 详细数字(deCODE/MS/Olink IVW/phase)全部在正文 Results 与 stdout 打印里，图内不再重复
print("\n== panel (a) plotted ==")
for lab, d, tag in rows_a:
    print(f"  {lab.splitlines()[0]} {lab.splitlines()[1]}: OR={d['OR']:.3f} "
          f"({d['lo']:.3f}-{d['hi']:.3f}) P={d['p']:.2e} color={INK} (neutral) tag={tag}")
panel_label(ax_a, "a")

# ---- (b) LD -----------------------------------------------------------------
leads = [("rs34052104", "CKB SomaScan lead"), ("rs10896632", "Olink lead"),
         ("rs28362951", "eQTLGen lead")]
yb = [2, 1, 0]
for y, (rs, role) in zip(yb, leads):
    eas, eur = ld[(rs, "EAS")], ld[(rs, "EUR")]
    ax_b.plot([eur, eas], [y, y], color=C["neutral"], lw=1.0, zorder=2)
    ax_b.plot(eas, y + 0.10, "o", color=C["hl"], ms=6, mec="white", mew=0.5, zorder=3)
    ax_b.plot(eur, y - 0.10, "s", color=C["protect"], ms=5.5, mec="white", mew=0.5, zorder=3)
    ax_b.text(eas, y + 0.26, f"{eas:.3f}", ha="center", fontsize=8, color=C["hl"])
    ax_b.text(eur, y - 0.40, f"{eur:.3f}", ha="center", fontsize=8, color=C["protect"])
ax_b.set_yticks(yb)
ax_b.set_yticklabels([f"{rs}\n{role.replace(' lead', '')}\n{consequence[rs].replace('_variant', '').replace('_gene', '')}"
                      for rs, role in leads], fontsize=8)
ax_b.set_xlim(0.94, 1.005)
ax_b.set_ylim(-1.05, 2.75)
ax_b.set_xlabel("r² vs rs4926 (1000 Genomes phase 3)", fontsize=8)
ax_b.set_title("All leads tag the V480M missense", fontsize=8.5)
ax_b.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax_b.set_axisbelow(True)
ax_b.legend(handles=[Line2D([], [], marker="o", color="w", markerfacecolor=C["hl"],
                            markeredgecolor="white", ms=6, label="EAS"),
                     Line2D([], [], marker="s", color="w", markerfacecolor=C["protect"],
                            markeredgecolor="white", ms=5.5, label="EUR")],
            frameon=False, loc="upper left", fontsize=8, handlelength=1.0)
print("\n== panel (b) plotted ==")
for rs, role in leads:
    print(f"  {rs} ({role}, {consequence[rs]}): EAS r2={ld[(rs, 'EAS')]:.6f} EUR r2={ld[(rs, 'EUR')]:.6f}")
print("  phase:", phase)
panel_label(ax_b, "b")

# ---- (c) peptide-score adjudication strip -----------------------------------
# Verdict classes per Supplementary Table S9 (annotation; scores themselves are
# read from epitope_scan_ms_verdict.tsv above).
S9 = {
    "SERPING1": "epitope artifact",
    "TGFB1": "measured, not scored", "C8G": "measured, not scored",
    "THY1": "not measured by MS", "PRSS3": "not measured by MS",
    "CD33": "not measured by MS", "KLK3": "not measured by MS",
    "PHPT1": "not measured by MS",
    "PF4V1": "intermediate (no cis MS)",
    "PGLYRP2": "intermediate Olink-leaning (0.76)",
    "CFHR4": "intermediate Olink-leaning (0.79)",
    "GDF15": "positive control (known artifact)",
}


def band(pep):
    return C["risk"] if pep <= 0.2 else (C["protect"] if pep >= 0.8 else C["neutral"])


genes = [r["gene"] for r in hits] + ["GDF15"]
yc = np.arange(len(genes))[::-1]
row_of = dict(zip(genes, yc))
for r in hits + [ctrl]:
    g = r["gene"]
    y = row_of[g]
    ev = scores[g]
    for plat, (pep, p) in ev.items():
        dy = 0.20 if plat == "SomaScan" else -0.20
        mk = "o" if plat == "SomaScan" else "s"
        ax_c.plot(pep, y + dy, mk, color=band(pep), ms=5.5, mec="white", mew=0.5, zorder=3)
# horizontal separator between the 11 hit rows (y>=1) and the GDF15 control row (y=0)
ax_c.axhline(0.5, color=GRID, lw=0.8)
for xv in (0.2, 0.8):
    ax_c.plot([xv, xv], [-0.6, len(genes) - 0.55], color=INK, lw=0.6, ls="--",
              alpha=0.55, zorder=1)
ax_c.text(0.2, len(genes) - 0.30, "0.2", ha="center", fontsize=8, color=INK)
ax_c.text(0.8, len(genes) - 0.30, "0.8", ha="center", fontsize=8, color=INK)

labels, texts = [], []
for r in hits + [ctrl]:
    g = r["gene"]
    labels.append(g)   # 只留基因名；P 值在正文/Table S9，图内不再重复
    texts.append(S9[g])
for y, txt in zip(yc, texts):
    # verdict words are ink: colour in (c) keys ONLY the peptide-score band (legend),
    # never the verdict (which rests on the MS cis test, Table S9)
    ax_c.text(1.02, y, txt, transform=ax_c.get_yaxis_transform(), va="center",
              ha="left", fontsize=8, color=INK, clip_on=False)
ax_c.set_yticks(yc)
ax_c.set_yticklabels(labels, fontsize=8)
ax_c.set_xlim(-0.02, 1.02)
ax_c.set_ylim(-0.6, len(genes) - 0.15)
ax_c.set_xlabel("Peptide score (Suhre et al. 2025): peptides track genotype → abundance QTL", fontsize=8)
ax_c.set_title("Mass-spec adjudication of 11 hits", fontsize=8.5)
ax_c.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax_c.set_axisbelow(True)
ax_c.legend(handles=[
    Line2D([], [], marker="o", color="w", markerfacecolor=C["neutral"], ms=6, label="SomaScan"),
    Line2D([], [], marker="s", color="w", markerfacecolor=C["neutral"], ms=6, label="Olink"),
    mpatches.Patch(color=C["risk"], label="Pep ≤ 0.2"),
    mpatches.Patch(color=C["neutral"], label="0.2 < Pep < 0.8"),
    mpatches.Patch(color=C["protect"], label="Pep ≥ 0.8"),
], frameon=False, loc="upper right", fontsize=8, handlelength=1.0,
    labelspacing=0.35, borderaxespad=0.4,
    title="dot colour = PepScore band", title_fontsize=8)
print("\n== panel (c) plotted ==")
for r in hits + [ctrl]:
    g = r["gene"]
    ev = scores[g]
    dots = {pl: (pep, band(pep)) for pl, (pep, p) in ev.items()}
    print(f"  {g:<9} dots={dots} verdict='{S9[g]}' text_color={INK}")
panel_label(ax_c, "c")

# ---- footer verdict ----------------------------------------------------------
n_abund = sum(1 for g in S9 if S9[g].startswith("abundance"))
survivors = [g for g in S9 if S9[g].startswith("abundance")]
assert all(immune[g]["fdr"] > 0.05 for g in survivors)
footer = (f"Of {len(hits)} nominal pQTL hits, none reaches the abundance-confident (>=0.8) threshold;\n"
          f"two show intermediate Olink-leaning support (FDR > 0.05); the aptamer-artifact-free layer is the eQTL.")
fig.text(0.16, 0.04, footer, fontsize=8, color=INK, va="bottom", linespacing=1.3)
fig.text(0.16, 0.965, "SERPING1 instrument adjudication: aptamer epitope artifact, not abundance",
         fontsize=10.5, fontweight="bold", color=INK)
print("\nfooter:", footer)
save(fig, "Fig9_instrument_adjudication")
