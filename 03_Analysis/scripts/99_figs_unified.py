#!/usr/bin/env python3
"""Regenerate all manuscript figures in ONE unified style (plot_style.py).

Fig1 study design · Fig2 MR forest · Fig3 coloc scatter · Fig4 KM survival ·
Fig5 tumor/normal · Fig6 MSI-H enrichment (TCGA+GSE39582) · Fig7 microenvironment ·
Fig8 single-cell cell-type localization.
"""
# DEPRECATED (2026-12-11 audit): legacy constants (HR 1.149) and legacy output
# names that COLLIDE with current Fig2/Fig3 generators (38_/51_). Running this
# would silently downgrade shipped figures. Current generators: 37_/38_/39_/51_.
raise SystemExit("99_figs_unified.py is deprecated; use the numbered figure scripts (37_/38_/39_/51_ etc.).")
import sys, os, csv, gzip, math
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

DATA = "03_Analysis/data/"
GEO = "02_Data/GEO/"

# =====================================================================
# Fig 2 — MR forest plot (SERPING1 across layers & outcomes)
# =====================================================================
def fig2_forest():
    rows = [
        ("pQTL (CKB, East Asian) → CRC",       1.101, 1.048, 1.157, 1.45e-4, "risk"),
        ("eQTL (eQTLGen) → CRC",               1.430, 1.190, 1.719, 1.36e-4, "risk"),
        ("pQTL (CKB) → Gastric cancer",        1.032, 0.981, 1.085, 0.225,  "neutral"),
        ("Cross-population meta → CRC",        1.047, 1.017, 1.077, 1.77e-3, "risk"),
        ("Olink pQTL (ProteoNexus), lead IV", 0.568, 0.424, 0.761, 1.46e-4, "protect"),
    ]
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    y = np.arange(len(rows))[::-1]
    for i, (label, or_, lo, hi, p, kind) in enumerate(rows):
        color = C[kind] if kind in C else C["ink"]
        ax.errorbar(or_, y[i], xerr=[[or_ - lo], [hi - or_]], fmt="o",
                    color=color, ecolor=color, elinewidth=1.2, ms=5,
                    capsize=3, markeredgewidth=0.8, zorder=3)
    ax.axvline(1.0, color=C["ink"], lw=0.8, ls="--", zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xscale("log")
    ax.set_xlim(0.4, 2.0)
    ax.set_xticks([0.5, 0.75, 1.0, 1.25, 1.5, 2.0])
    ax.set_xticklabels(["0.5", "0.75", "1.0", "1.25", "1.5", "2.0"])
    ax.set_xlabel("Odds ratio (log scale)")
    ax.set_title("SERPING1 → colorectal / gastric cancer")
    ax.tick_params(axis="y", length=0)
    # significance asterisks
    for i, r in enumerate(rows):
        p = r[4]
        if p is not None:
            s = "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."
            ax.text(1.9, y[i], s, va="center", ha="right", fontsize=7, color=C["ink"])
    save(fig, "Fig2_SERPING1_forest")

# =====================================================================
# Fig 3 — colocalization scatter (−log10 pQTL vs −log10 CRC)
# =====================================================================
def fig3_coloc():
    pos, pp, pc = [], [], []
    with open(DATA + "coloc_serping1.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pos.append(int(float(r["POS"]))); pp.append(float(r["p_pqtl"])); pc.append(float(r["p_crc"]))
    pp, pc = np.array(pp), np.array(pc)
    lp, lc = -np.log10(pp), -np.log10(pc)
    lead = int(np.argmin(pp))
    fig, ax = plt.subplots(figsize=(3.6, 3.2))
    ax.scatter(lp, lc, s=14, c=C["neutral"], alpha=0.55, edgecolors="none", zorder=2)
    ax.scatter([lp[lead]], [lc[lead]], s=60, c=C["risk"], edgecolors=C["ink"],
               linewidths=0.6, zorder=3, label="Lead pQTL")
    ax.set_xlabel("−log10(P) pQTL (SERPING1)")
    ax.set_ylabel("−log10(P) CRC GWAS")
    ax.set_title("Colocalization, chr11 cis region")
    ax.text(0.03, 0.95, "PP.H4 = 86.4%", transform=ax.transAxes, va="top",
            fontsize=8, fontweight="bold", color=C["ink"])
    ax.legend(loc="lower right", frameon=False)
    save(fig, "Fig3_SERPING1_coloc")

# =====================================================================
# Fig 4 — Kaplan–Meier (TCGA, median split)
# =====================================================================
def fig4_km():
    t, e, z = [], [], []
    with open(DATA + "cbioportal_serping1.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            t.append(float(r["OS_months"])); e.append(int(float(r["OS_event"]))); z.append(float(r["SERPING1_z"]))
    t, e, z = np.array(t), np.array(e), np.array(z)
    hi = z >= np.median(z)
    res = logrank_test(t[hi], t[~hi], e[hi], e[~hi])
    pv = res.p_value
    hr = 1.149; hr_p = 0.043  # univariate Cox, per SD (manuscript)
    fig, ax = plt.subplots(figsize=(3.6, 3.2))
    kmf = KaplanMeierFitter()
    for grp, name, col in [(True, "SERPING1-high", C["risk"]), (False, "SERPING1-low", C["protect"])]:
        kmf.fit(t[hi == grp], e[hi == grp], label=name)
        kmf.plot_survival_function(ax=ax, color=col, lw=1.4, ci_show=False)
    ax.set_xlabel("Overall survival (months)")
    ax.set_ylabel("Survival probability")
    ax.set_ylim(0, 1.02)
    ax.set_title("TCGA COAD/READ (n = 588)")
    ax.text(0.03, 0.08, f"log-rank P = {pv:.3f}\nCox HR = {hr:.3f} (P = {hr_p:.3f})",
            transform=ax.transAxes, va="bottom", fontsize=7.5, color=C["ink"])
    ax.legend(frameon=False, loc="upper right")
    save(fig, "Fig4_SERPING1_KM")

# =====================================================================
# Fig 5 — tumor vs normal box plot
# =====================================================================
def fig5_tumor_normal():
    g, v = [], []
    with open(DATA + "serping1_tumor_normal.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g.append(r["group"]); v.append(float(r["SERPING1_FPKM"]))
    g = np.array(g); v = np.array(v)
    tumor = v[g == "Tumor"]; normal = v[g == "Normal"]
    lfc = np.log2(np.median(tumor) / np.median(normal))
    U, p = stats.mannwhitneyu(tumor, normal, alternative="two-sided")
    fig, ax = plt.subplots(figsize=(2.9, 3.2))
    bp = ax.boxplot([tumor, normal], positions=[0, 1], widths=0.5,
                    patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", lw=1.2))
    for patch, col in zip(bp["boxes"], [C["risk"], C["protect"]]):
        patch.set_facecolor(col); patch.set_alpha(0.85)
    # jitter
    rng = np.random.default_rng(0)
    for i, arr in enumerate([tumor, normal]):
        ax.scatter(i + rng.normal(0, 0.04, len(arr)), arr, s=8,
                   color=C["ink"], alpha=0.35, edgecolors="none", zorder=3)
    ax.set_xticks([0, 1]); ax.set_xticklabels([f"Tumor\n(n={len(tumor)})", f"Normal\n(n={len(normal)})"])
    ax.set_ylabel("SERPING1 (FPKM, log)")
    ax.set_yscale("log")
    ax.set_title("TCGA colon")
    ax.text(0.5, 0.97, f"log2 FC = {lfc:.2f}\nP = {p:.1e}", transform=ax.transAxes,
            ha="center", va="top", fontsize=7.5, color=C["ink"])
    save(fig, "Fig5_SERPING1_tumor_normal")

# =====================================================================
# Fig 6 — MSI-H enrichment (TCGA + GSE39582)
# =====================================================================
def fig6_msi():
    # TCGA
    z, msi = [], []
    with open(DATA + "serping1_subtypes.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["msi"] == "":
                continue
            z.append(float(r["SERPING1_z"])); msi.append(float(r["msi"]))
    z = np.array(z); msi = np.array(msi)
    mh = z[msi >= 0.4]; ms = z[msi < 0.4]
    U1, p1 = stats.mannwhitneyu(mh, ms, alternative="two-sided")
    # GSE39582
    gv, gm = [], []
    with open(DATA + "gse39582_serping1.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["mmr"] in ("dMMR", "pMMR"):
                gv.append(float(r["SERPING1"])); gm.append(r["mmr"])
    gv = np.array(gv); gm = np.array(gm)
    dmmr = gv[gm == "dMMR"]; pmmr = gv[gm == "pMMR"]
    U2, p2 = stats.mannwhitneyu(dmmr, pmmr, alternative="two-sided")

    fig, axes = plt.subplots(1, 2, figsize=(5.4, 3.1))
    # TCGA panel
    ax = axes[0]
    bp = ax.boxplot([ms, mh], positions=[0, 1], widths=0.5, patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", lw=1.2))
    for patch, col in zip(bp["boxes"], [C["protect"], C["risk"]]):
        patch.set_facecolor(col); patch.set_alpha(0.85)
    rng = np.random.default_rng(1)
    for i, arr in enumerate([ms, mh]):
        ax.scatter(i + rng.normal(0, 0.04, len(arr)), arr, s=6, color=C["ink"], alpha=0.3, edgecolors="none", zorder=3)
    ax.set_xticks([0, 1]); ax.set_xticklabels([f"MSS\n(n={len(ms)})", f"MSI-H\n(n={len(mh)})"])
    ax.set_ylabel("SERPING1 (z-score)")
    ax.set_title("TCGA")
    ax.text(0.5, 0.97, f"P = {p1:.1e}", transform=ax.transAxes, ha="center", va="top", fontsize=7.5)
    panel_label(ax, "a")
    # GSE39582 panel
    ax = axes[1]
    bp = ax.boxplot([pmmr, dmmr], positions=[0, 1], widths=0.5, patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", lw=1.2))
    for patch, col in zip(bp["boxes"], [C["protect"], C["risk"]]):
        patch.set_facecolor(col); patch.set_alpha(0.85)
    for i, arr in enumerate([pmmr, dmmr]):
        ax.scatter(i + rng.normal(0, 0.04, len(arr)), arr, s=6, color=C["ink"], alpha=0.3, edgecolors="none", zorder=3)
    ax.set_xticks([0, 1]); ax.set_xticklabels([f"pMMR\n(n={len(pmmr)})", f"dMMR\n(n={len(dmmr)})"])
    ax.set_title("GSE39582")
    ax.text(0.5, 0.97, f"P = {p2:.1e}", transform=ax.transAxes, ha="center", va="top", fontsize=7.5)
    panel_label(ax, "b")
    fig.suptitle("SERPING1 is enriched in MSI-H colorectal cancer", fontsize=9, y=1.04)
    save(fig, "Fig6_MSI_enrichment")

# =====================================================================
# Fig 7 — microenvironment log2FC (high vs low SERPING1)
# =====================================================================
def fig7_microenv():
    cat_en = {"补体": "Complement", "免疫检查点": "Immune checkpoint",
              "巨噬细胞": "Macrophage", "T细胞": "T cell"}
    genes, cats, lfc, p = [], [], [], []
    with open(DATA + "serping1_high_low_panel_superseded_toil.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes.append(r["gene"]); cats.append(cat_en.get(r["category"], r["category"]))
            lfc.append(float(r["log2FC"])); p.append(float(r["p"]))
    order = np.argsort(lfc)[::-1]
    genes = [genes[i] for i in order]; cats = [cats[i] for i in order]
    lfc = [lfc[i] for i in order]; p = [p[i] for i in order]
    catcol = {c: C["cat"][j % len(C["cat"])] for j, c in enumerate(dict.fromkeys(cats))}
    fig, ax = plt.subplots(figsize=(4.6, 4.4))
    y = np.arange(len(genes))[::-1]
    for i, (g_, l, pv) in enumerate(zip(genes, lfc, p)):
        c = catcol[cats[i]]
        ax.barh(y[i], l, height=0.6, color=c, alpha=0.85, zorder=2)
        if pv < 0.05:
            ax.text(l + (0.02 if l >= 0 else -0.02), y[i], "*" if pv >= 1e-3 else "***",
                    va="center", ha="left" if l >= 0 else "right", fontsize=7, color=C["ink"])
    ax.axvline(0, color=C["ink"], lw=0.7)
    ax.set_yticks(y); ax.set_yticklabels(genes, fontsize=7)
    ax.set_xlabel("log2 fold-change (SERPING1-high vs low)")
    ax.set_title("Immunosuppressive microenvironment in SERPING1-high tumors")
    handles = [plt.Rectangle((0, 0), 1, 1, color=catcol[c]) for c in dict.fromkeys(cats)]
    ax.legend(handles, list(dict.fromkeys(cats)), frameon=False, loc="lower right", fontsize=7)
    save(fig, "Fig7_SERPING1_microenvironment")

# =====================================================================
# Fig 8 — single-cell cell-type localization
# =====================================================================
def fig8_celltype():
    # all cells + mid-level cell type (finer granularity)
    celltype = {}
    with gzip.open(GEO + "GSE178341_cluster.csv.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        icell = hdr.index("sampleID"); ityp = hdr.index("clMidwayPr")
        for line in fh:
            p = line.rstrip("\n").split(",")
            if len(p) > ityp:
                celltype[p[icell]] = p[ityp]
    # SERPING1-expressing cells (UMI)
    expr = {}
    with open(DATA + "gse178341_serping1_cells.tsv") as fh:
        next(fh)
        for line in fh:
            c, v = line.rstrip("\n").split("\t")
            expr[c] = float(v)
    # mean UMI across ALL cells per type (zeros included)
    from collections import defaultdict
    total = defaultdict(float); count = defaultdict(int)
    for cid, ct in celltype.items():
        count[ct] += 1
        total[ct] += expr.get(cid, 0.0)
    means = {ct: total[ct] / count[ct] for ct in count}
    order = sorted(means, key=means.get, reverse=True)[:10]  # top 10 expressors
    vals = [means[c] for c in order]
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    colors = [C["cat"][i % len(C["cat"])] for i in range(len(order))]
    ax.bar(np.arange(len(order)), vals, color=colors, alpha=0.9, width=0.65)
    ax.set_xticks(np.arange(len(order))); ax.set_xticklabels(order, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("Mean SERPING1 (UMI)")
    ax.set_title("SERPING1 cell-type localization (GSE178341)")
    for i, v in enumerate(vals):
        ax.text(i, v + max(vals) * 0.02, f"{v:.2f}", ha="center", fontsize=6.5, color=C["ink"])
    save(fig, "Fig8_SERPING1_celltype")

# =====================================================================
# Fig 1 — study design schematic
# =====================================================================
def fig1_study_design():
    fig, ax = plt.subplots(figsize=(6.8, 3.4))
    ax.axis("off")
    box = dict(boxstyle="round,pad=0.5", facecolor="#F5F5F5", edgecolor=C["ink"], lw=0.8)
    box_hl = dict(boxstyle="round,pad=0.5", facecolor="#FDECEA", edgecolor=C["risk"], lw=1.0)
    def node(x, y, text, style=box, fs=7.5):
        ax.text(x, y, text, ha="center", va="center", fontsize=fs, bbox=style)
    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="->", color=C["ink"], lw=1.0))
    # exposures
    node(0.16, 0.82, "Exposure 1\nCKB plasma pQTL\n7,289 proteins (n=3,965)", box_hl)
    node(0.16, 0.50, "Exposure 2\neQTLGen whole-blood eQTL\n(n=31,684)")
    node(0.50, 0.66, "Mendelian randomization\n+ MHC exclusion (chr6:25.5–34.0 Mb)")
    node(0.84, 0.82, "Outcome 1\nBBJ colorectal cancer\n8,305 cases")
    node(0.84, 0.50, "Outcome 2\nBBJ gastric cancer\n7,921 cases")
    node(0.50, 0.34, "Lead: SERPING1\n(complement C1 inhibitor)")
    node(0.16, 0.18, "Validation\ncoloc · Steiger · reverse MR")
    node(0.50, 0.18, "Clinical validation\nTCGA (n=588) · GSE39582 (n=579) · GSE14333 (n=290)")
    node(0.84, 0.18, "Functional context\nbulk + single-cell (GSE178341)")
    for x1, y1, x2, y2 in [(0.24, 0.82, 0.44, 0.68), (0.24, 0.50, 0.44, 0.64),
                            (0.56, 0.66, 0.76, 0.82), (0.56, 0.66, 0.76, 0.50),
                            (0.50, 0.56, 0.50, 0.44), (0.42, 0.34, 0.24, 0.22),
                            (0.50, 0.26, 0.50, 0.26), (0.58, 0.34, 0.76, 0.22)]:
        arrow(x1, y1, x2, y2)
    ax.set_title("Study design", fontsize=9)
    save(fig, "Fig1_study_design")

if __name__ == "__main__":
    fig2_forest()
    fig3_coloc()
    fig4_km()
    fig5_tumor_normal()
    fig6_msi()
    fig7_microenv()
    fig8_celltype()
    fig1_study_design()
    print("ALL FIGURES DONE")
