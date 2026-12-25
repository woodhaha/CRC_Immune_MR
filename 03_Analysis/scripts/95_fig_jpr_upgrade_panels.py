#!/usr/bin/env python3
"""95_fig_jpr_upgrade_panels.py

Renders publication-grade ACS JPR dual-column (183 mm = 7.20 in exact width) upgrade figures:
  1. Fig16_proteome_pav_and_v480m_structure.{pdf,png} (Main Fig 5):
       a) Canonical direct PAV enrichment in multi-aptamer sign flips (14/22 [63.6%] vs
          25/99 [25.3%], OR=5.18, P=9.06e-4) & exact-rsID MSPA < 0.2 (12/20 vs 9/32, OR=3.83, P=0.041)
       b) East Asian vs European MAF divergence of 256 direct same-gene canonical PAV cis-pQTLs
          (47 East-Asian-specific PAV aptamers across 42 proteins with EUR MAF < 0.01)
       c) Top opposite-sign multi-aptamer pairs in BioBank Japan CRC MR (22/121 = 18.2%)
       d) Structural proteomics projection of Active (PDB 5DU3, Val458) vs Latent
          (PDB 2OAY, Met458) Human C1-INH showing buried strand s4B Val480Met (+22.9 A^3,
          8 hydrophobic side-chain contacts <= 5 A + Val356 backbone H-bond), 31.98 A to P1 Arg466.
  2. Fig17_cp10k_pseudobulk_and_ph_audit.{pdf,png}:
       Depth-normalized log1p(CP10k) patient-level pseudo-bulk across GSE178341 & GSE144735
       + Multivariable Cox & Grambsch-Therneau Schoenfeld PH diagnostics.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Analysis" / "data"
FIGS = ROOT / "03_Analysis" / "figures"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 7.5,
    "axes.titlesize": 8.5,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8,
    "legend.fontsize": 6.5,
    "axes.linewidth": 0.7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

CRIMSON = "#B2182B"
TEAL = "#0F766E"
NAVY = "#1E3A5F"
AMBER = "#D97706"
SLATE = "#64748B"
LIGHT_BG = "#F8FAFC"


def build_fig16():
    audit = pd.read_csv(DATA / "ckb_988_variant_vep_pav_audit.tsv", sep="\t")
    multi = pd.read_csv(DATA / "ckb_58_multiaptamer_anatomy.tsv", sep="\t")
    summ = json.loads((DATA / "ckb_upgrade_summary_stats.json").read_text(encoding="utf-8"))
    ca = pd.read_csv(DATA / "serping1_5du3_vs_2oay_ca_coords.tsv", sep="\t")
    contacts = pd.read_csv(DATA / "serping1_v480m_structural_contacts.tsv", sep="\t")
    st_sum = json.loads((DATA / "serping1_v480m_structure_summary.json").read_text(encoding="utf-8"))

    # Deduplicate audit by (protein, aptamer) keeping min pval
    audit = audit.sort_values("pval").drop_duplicates(subset=["protein", "aptamer"], keep="first")

    # Exact ACS JPR dual-column width: 183 mm = 7.20 in, height = 6.05 in (154 mm < 234 mm)
    fig = plt.figure(figsize=(7.20, 6.05), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.28, left=0.115, right=0.975, top=0.955, bottom=0.085)

    # ---- Panel a: Direct Canonical PAV Enrichment in Opposite-Sign Multi-Aptamer & MSPA < 0.2 ----
    ax1 = fig.add_subplot(gs[0, 0])
    cats = ["Opposite-sign\nmulti-aptamer\n(n = 22)", "Concordant\nmulti-aptamer\n(n = 99)",
            "Exact-rsID\ndirect PAV\n(n = 20)", "Exact-rsID\nnon-PAV\n(n = 32)"]
    vals = [14 / 22 * 100, 25 / 99 * 100, 12 / 20 * 100, 9 / 32 * 100]
    counts_lbl = ["14/22\n(63.6%)", "25/99\n(25.3%)", "12/20\n(60.0%)", "9/32\n(28.1%)"]
    colors = [CRIMSON, TEAL, AMBER, SLATE]
    x = np.array([0, 1.0, 2.4, 3.4])
    bars = ax1.bar(x, vals, width=0.68, color=colors, edgecolor="black", linewidth=0.5, alpha=0.92)
    for xi, vi, lbl in zip(x, vals, counts_lbl):
        ax1.text(xi, vi + 2.5, lbl, ha="center", va="bottom", fontsize=6.4, fontweight="bold")
    # Bracket 1: Multi-aptamer PAV enrichment (P = 9.1e-4)
    ax1.plot([0, 0, 1.0, 1.0], [79, 82, 82, 79], color="black", lw=0.8)
    ax1.text(0.5, 83.5, r"OR = 5.18, $P = 9.1\times10^{-4}$", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=CRIMSON)
    # Bracket 2: Exact-rsID MSPA < 0.2 (NOW SIGNIFICANT P = 0.041!)
    ax1.plot([2.4, 2.4, 3.4, 3.4], [79, 82, 82, 79], color="black", lw=0.8)
    ax1.text(2.9, 83.5, "OR = 3.83, P = 0.041", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color="#78350F")
    ax1.axvline(1.7, color="#CBD5E1", ls="--", lw=0.8)
    ax1.text(0.5, 96, "Canonical Same-Gene PAV (%)", ha="center", va="top", fontsize=6.4, style="italic", color=NAVY)
    ax1.text(2.9, 96, "LC-MS MSPA < 0.2 (%)", ha="center", va="top", fontsize=6.4, style="italic", color=NAVY)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=6.2)
    ax1.set_ylim(0, 102)
    ax1.set_ylabel("Percentage (%)")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.set_title("a  Variant-Level PAV & Multi-Aptamer Audit (n = 1,069)", loc="left", fontweight="bold", pad=6)

    # ---- Panel b: East Asian vs European MAF Divergence of 245 Direct Same-Gene PAVs ----
    ax2 = fig.add_subplot(gs[0, 1])
    pav_df = audit[(audit["same_gene_pav"] == 1) & audit["eas_maf"].notna() & audit["eur_maf"].notna()].copy()
    pav_df["eas_maf"] = pd.to_numeric(pav_df["eas_maf"], errors="coerce")
    pav_df["eur_maf"] = pd.to_numeric(pav_df["eur_maf"], errors="coerce")
    pav_df = pav_df.dropna(subset=["eas_maf", "eur_maf"])

    is_eas_spec = (pav_df["eas_maf"] >= 0.02) & (pav_df["eur_maf"] < 0.01)
    is_eas_enr = (~is_eas_spec) & ((pav_df["eas_maf"] - pav_df["eur_maf"]) >= 0.10)
    is_other = (~is_eas_spec) & (~is_eas_enr)

    ax2.plot([0, 0.52], [0, 0.52], ls="--", color="#94A3B8", lw=0.8, zorder=1)
    ax2.axvspan(0, 0.01, color="#FEE2E2", alpha=0.55, zorder=0)
    ax2.scatter(pav_df.loc[is_other, "eur_maf"], pav_df.loc[is_other, "eas_maf"],
                s=14, color=SLATE, alpha=0.55, edgecolors="none", label=f"Shared PAVs (n={is_other.sum()})")
    ax2.scatter(pav_df.loc[is_eas_enr, "eur_maf"], pav_df.loc[is_eas_enr, "eas_maf"],
                s=22, color=AMBER, alpha=0.85, edgecolors="black", lw=0.3, label=f"EAS-enriched (Δ≥0.10, n={is_eas_enr.sum()})")
    ax2.scatter(pav_df.loc[is_eas_spec, "eur_maf"], pav_df.loc[is_eas_spec, "eas_maf"],
                s=28, color=CRIMSON, alpha=0.92, edgecolors="black", lw=0.4, label=f"EAS-specific (EUR<1%, n={is_eas_spec.sum()})")

    # Also plot SERPING1 V480M (rs4926: EUR=0.266, EAS=0.094) as reference star!
    ax2.scatter([0.266], [0.094], s=75, marker="*", color=TEAL, edgecolors="black", lw=0.5, zorder=6, label="SERPING1 V480M (LD=1.0)")
    ax2.annotate("SERPING1\nV480M", xy=(0.266, 0.094), xytext=(0.31, 0.045),
                 fontsize=6.2, fontweight="bold", color=TEAL,
                 arrowprops=dict(arrowstyle="-", color=TEAL, lw=0.6))

    # Label key EAS-specific coding PAVs (non-overlapping vertical offsets)
    ann_specs = [
        ("ALDH2", (0.105, 0.220), "ALDH2 E504K\n(P=3.0e-13)"),
        ("GAA", (0.120, 0.174), "GAA G576S"),
        ("KREMEN1", (0.155, 0.135), "KREMEN1 R157S"),
        ("KL", (0.125, 0.095), "KL P514S"),
        ("GZMA", (0.115, 0.032), "GZMA W153L\n(P=0.026)"),
    ]
    for gene, xy_txt, lbl in ann_specs:
        sub = pav_df[pav_df["protein"] == gene]
        if len(sub):
            r0 = sub.iloc[0]
            ax2.annotate(lbl, xy=(r0["eur_maf"], r0["eas_maf"]), xytext=xy_txt,
                         fontsize=5.8, fontweight="bold" if gene in ("ALDH2", "GZMA") else "normal",
                         color=CRIMSON, arrowprops=dict(arrowstyle="-", color=CRIMSON, lw=0.5))

    ax2.set_xlim(-0.015, 0.52)
    ax2.set_ylim(-0.015, 0.52)
    ax2.set_xlabel("1000G European MAF")
    ax2.set_ylabel("1000G East Asian MAF")
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.9, fontsize=5.8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.set_title(f"b  {int(is_eas_spec.sum())} EAS-Specific Coding PAVs (EUR < 1%)", loc="left", fontweight="bold", pad=6)

    # ---- Panel c: Top Opposite-Sign Multi-Aptamer Pairs in CKB CRC MR ----
    ax3 = fig.add_subplot(gs[1, 0])
    opp = multi[multi["opposite_sign"] == 1].sort_values("apt1_pval").head(8).copy()
    y_pos = np.arange(len(opp))[::-1]
    ax3.axvline(1.0, color="black", ls="--", lw=0.75)
    for yi, (_, r) in zip(y_pos, opp.iterrows()):
        or1, or2 = float(r["apt1_OR"]), float(r["apt2_OR"])
        # Clamp display slightly if extreme
        ax3.plot([or1, or2], [yi, yi], color="#94A3B8", lw=1.2, zorder=1)
        ax3.scatter([or1], [yi], color=CRIMSON if or1 > 1 else TEAL, s=34, zorder=3, edgecolors="black", lw=0.4)
        ax3.scatter([or2], [yi], color=CRIMSON if or2 > 1 else TEAL, s=34, marker="s", zorder=3, edgecolors="black", lw=0.4)
        tag = "PAV" if int(r["any_same_gene_pav"]) == 1 else ("LD-PAV" if r["protein"] == "SERPING1" else "non-PAV")
        tag_col = CRIMSON if "PAV" in tag and tag != "non-PAV" else SLATE
        xmax_p = max(or1, or2)
        ax3.text(xmax_p + 0.018, yi, f"{tag} ({float(r['top2_dist_kb']):.1f} kb)", va="center", ha="left", fontsize=5.9, color=tag_col, fontweight="bold" if r["protein"] == "SERPING1" else "normal")
    ax3.set_yticks(y_pos)
    ax3.set_yticklabels([f"{r['protein']}" for _, r in opp.iterrows()], fontsize=6.6, fontweight="bold")
    ax3.set_xlim(0.76, 1.58)
    ax3.set_xlabel("BBJ CRC Wald Odds Ratio (Aptamer 1 ○ vs Aptamer 2 □)")
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.set_title("c  Opposite-Sign Multi-Aptamer Pairs (22/121 = 18.2%)", loc="left", fontweight="bold", pad=6)

    # ---- Panel d: 3D/2D Structural Proteomics Projection of C1-INH Active 5DU3 (Val458) vs Latent 2OAY (Met458) ----
    ax4 = fig.add_subplot(gs[1, 1])
    # PCA-like clean 2D projection of active 5DU3 vs latent 2OAY C-alpha coordinates (X vs Y rotated for clear RCL vs s1C separation)
    # Use principal axes of 5DU3 CA cloud so the serpin core & RCL loop are maximally readable!
    xyz5 = ca[["x_5du3", "y_5du3", "z_5du3"]].values
    xyz2 = ca[["x_2oay_aln", "y_2oay_aln", "z_2oay_aln"]].values
    ctr = xyz5.mean(axis=0)
    _, _, vt = np.linalg.svd(xyz5 - ctr)
    proj5 = (xyz5 - ctr) @ vt[:2].T
    proj2 = (xyz2 - ctr) @ vt[:2].T
    ca["u5"], ca["v5"] = proj5[:, 0], proj5[:, 1]
    ca["u2"], ca["v2"] = proj2[:, 0], proj2[:, 1]

    # Plot full serpin backbone (5DU3 active in light slate, 2OAY latent RCL inserted in soft amber)
    ax4.plot(ca["u5"], ca["v5"], color="#CBD5E1", lw=1.0, zorder=1, label="Active C1-INH (5DU3, Val458)")
    # Highlight RCL (432-448) in active 5DU3 vs latent 2OAY
    rcl = ca[(ca["mature_resseq"] >= 430) & (ca["mature_resseq"] <= 450)]
    ax4.plot(rcl["u5"], rcl["v5"], color=NAVY, lw=2.2, zorder=3, label="Active RCL (5DU3, P1 Arg466)")
    ax4.plot(rcl["u2"], rcl["v2"], color=AMBER, lw=1.8, ls="--", zorder=2, label="Latent RCL inserted (2OAY, Met458)")
    # Highlight beta-strand s4B (mature 455-461) & strand s5B + C-term tail (mature 466-476)
    s4b = ca[(ca["mature_resseq"] >= 455) & (ca["mature_resseq"] <= 461)]
    cterm = ca[(ca["mature_resseq"] >= 466) & (ca["mature_resseq"] <= 476)]
    ax4.plot(s4b["u5"], s4b["v5"], color=CRIMSON, lw=2.8, zorder=4, label="Strand s4B (V480M / rASA 2.6%)")
    ax4.plot(cterm["u5"], cterm["v5"], color=TEAL, lw=2.0, zorder=3, label="s5B + C-term tail (466–476)")

    # Plot 8 side-chain hydrophobic packing contacts (<=5 A) around Val458
    t_res = set(contacts[(contacts["is_seq_neighbor"] == 0) & (contacts["sidechain_le_5A"] == 1)]["mature_resseq"])
    c_df = ca[ca["mature_resseq"].isin(t_res)]
    ax4.scatter(c_df["u5"], c_df["v5"], s=20, color="#FCA5A5", edgecolors=CRIMSON, lw=0.5, zorder=5)

    # Mark Val458 (precursor V480) and Arg444 (precursor P1 R466)
    v458 = ca[ca["mature_resseq"] == 458].iloc[0]
    r444 = ca[ca["mature_resseq"] == 444].iloc[0]
    ax4.scatter([v458["u5"]], [v458["v5"]], s=85, marker="*", color=CRIMSON, edgecolors="black", lw=0.6, zorder=7)
    ax4.scatter([r444["u5"]], [r444["v5"]], s=48, marker="D", color=NAVY, edgecolors="black", lw=0.6, zorder=7)
    # Dashed distance line between Val458 and P1 Arg444 (32.0 A)
    ax4.plot([v458["u5"], r444["u5"]], [v458["v5"], r444["v5"]], color="black", ls=":", lw=1.0, zorder=6)
    mid_u, mid_v = (v458["u5"] + r444["u5"]) / 2, (v458["v5"] + r444["v5"]) / 2
    ax4.text(mid_u + 1.5, mid_v + 1.2, "32.0 Å", fontsize=6.4, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="#CBD5E1", alpha=0.9))

    ax4.annotate("V480M (mat. Val458, s4B)\n+22.9 Å³ | 8 SC contacts ≤5Å\nCore RMSD 2.14 Å (5DU3 vs 2OAY)",
                 xy=(v458["u5"], v458["v5"]), xytext=(-33, -23.5),
                 fontsize=5.3, fontweight="bold", color=CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF2F2", edgecolor=CRIMSON, lw=0.5),
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.7))
    ax4.annotate("P1 Arg466 (mat. 444)\n52.9 Å latent RCL shift",
                 xy=(r444["u5"], r444["v5"]), xytext=(15.5, 13.5),
                 fontsize=5.5, fontweight="bold", color=NAVY,
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.7))

    ax4.set_xlim(-35, 44)
    ax4.set_ylim(-26, 33)
    ax4.set_xlabel("Serpin Principal Axis 1 (Å)")
    ax4.set_ylabel("Serpin Principal Axis 2 (Å)")
    ax4.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=5.1, borderpad=0.3)
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)
    ax4.set_title("d  C1-INH 5DU3 (Val) vs 2OAY (Met) Pocket", loc="left", fontweight="bold", pad=6)

    out_pdf = FIGS / "Fig16_proteome_pav_and_v480m_structure.pdf"
    out_png = FIGS / "Fig16_proteome_pav_and_v480m_structure.png"
    fig.savefig(out_pdf, dpi=300)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"Saved {out_pdf.name} and {out_png.name}")


def build_fig17():
    p17 = DATA / "serping1_cp10k_pseudobulk_gse178341.tsv"
    p14 = DATA / "serping1_cp10k_pseudobulk_gse144735.tsv"
    pcox = DATA / "serping1_cox_multiv_and_ph_diagnostics.tsv"
    if not (p17.exists() and p14.exists() and pcox.exists()):
        print("Skipping Fig17 until Pillar 3 outputs complete.")
        return
    d17 = pd.read_csv(p17, sep="\t")
    d14 = pd.read_csv(p14, sep="\t")
    dcox = pd.read_csv(pcox, sep="\t")

    fig = plt.figure(figsize=(7.20, 4.55), dpi=300)
    gs = gridspec.GridSpec(1, 3, figure=fig, width_ratios=[1.02, 0.90, 1.24],
                           wspace=0.52, left=0.115, right=0.98, top=0.84, bottom=0.15)

    # Panel a: GSE178341 Patient-level Paired T-vs-N CP10k
    ax1 = fig.add_subplot(gs[0, 0])
    tn = d17[d17["contrast"] == "Paired_Tumor_vs_Normal"].copy()
    y = np.arange(len(tn))[::-1]
    deltas = tn["median_delta_cp10k"].values
    cols = [CRIMSON if v > 0 else TEAL for v in deltas]
    for idx, yi in enumerate(y):
        if idx % 2 == 0:
            ax1.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
    ax1.axvline(0, color="#555555", ls="--", lw=0.8, zorder=1)
    ax1.barh(y, deltas, height=0.58, color=cols, edgecolor="white", lw=0.4, alpha=0.92, zorder=2)
    for yi, (_, r) in zip(y, tn.iterrows()):
        v = float(r["median_delta_cp10k"])
        p = float(r["pval"])
        p_txt = f"{p:.1e}" if p < 0.001 else f"{p:.3g}"
        if v >= 0:
            ax1.text(v + 0.025, yi, f"{int(r['n_grp1_gt_grp2'])}/{int(r['n_grp1'])}, P={p_txt}",
                     va="center", ha="left", fontsize=5.6,
                     color="#7F1D1D" if p < 0.05 else "#333333",
                     fontweight="bold" if p < 0.05 else "normal")
        else:
            ax1.text(0.03, yi, f"{int(r['n_grp1_gt_grp2'])}/{int(r['n_grp1'])} up, P={p_txt}",
                     va="center", ha="left", fontsize=5.6, color=TEAL,
                     fontweight="bold" if p < 0.01 else "normal")
    ax1.set_yticks(y)
    ax1.set_yticklabels(tn["compartment"].str.replace("_", " "), fontsize=6.6)
    ax1.tick_params(axis="y", length=0)
    ax1.set_xlim(-0.48, 0.78)
    ax1.grid(axis="x", color="#ECECEC", lw=0.5, zorder=0); ax1.set_axisbelow(True)
    ax1.set_xlabel("Median Δ log1p(CP10k)\n(Tumour − Normal)", fontsize=7.3)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.text(-0.22, 1.09, "a", transform=ax1.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")
    ax1.set_title("GSE178341 Paired CP10k", fontsize=8.0, fontweight="bold", pad=8)

    # Panel b: GSE144735 Compartment CP10k Replication
    ax2 = fig.add_subplot(gs[0, 1])
    comp14 = d14[d14["contrast"] == "Compartment_AllCells"].sort_values("mean_cp10k", ascending=True)
    y2 = np.arange(len(comp14))
    for idx, yi in enumerate(y2):
        if idx % 2 == 1:
            ax2.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
    c2 = [CRIMSON if "Strom" in str(g) else (AMBER if "Myel" in str(g) else SLATE) for g in comp14["group"]]
    ax2.barh(y2, comp14["mean_cp10k"], height=0.58, color=c2, edgecolor="white", lw=0.4, alpha=0.92, zorder=2)
    for yi, (_, r) in zip(y2, comp14.iterrows()):
        ax2.text(float(r["mean_cp10k"]) + 0.04, yi, f"{float(r['mean_cp10k']):.2f} ({float(r['pos_pct']):.0f}%)",
                 va="center", fontsize=5.8, fontweight="bold" if "Strom" in str(r["group"]) else "normal")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(comp14["group"], fontsize=6.6)
    ax2.tick_params(axis="y", length=0)
    ax2.set_xlim(0, comp14["mean_cp10k"].max() * 1.56)
    ax2.grid(axis="x", color="#ECECEC", lw=0.5, zorder=0); ax2.set_axisbelow(True)
    ax2.set_xlabel("Mean log1p(CP10k)\n(GSE144735, 27,414 cells)", fontsize=7.3)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.text(-0.24, 1.09, "b", transform=ax2.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")
    ax2.set_title("GSE144735 CP10k Hierarchy", fontsize=8.0, fontweight="bold", pad=8)

    # Panel c: Multivariable Cox & Schoenfeld PH Diagnostics
    ax3 = fig.add_subplot(gs[0, 2])
    y3 = np.arange(len(dcox))[::-1]
    for idx, yi in enumerate(y3):
        if idx % 2 == 0:
            ax3.axhspan(yi - 0.44, yi + 0.44, color="#F7F8FA", lw=0, zorder=0)
    ax3.axvline(1.0, color="#555555", ls="--", lw=0.8, zorder=1)
    for yi, (_, r) in zip(y3, dcox.iterrows()):
        hr, lo, hi = float(r["HR"]), float(r["CI_lo"]), float(r["CI_hi"])
        p_cox = float(r["cox_p"])
        p_ph = float(r["schoenfeld_serping1_p"])
        col = CRIMSON if p_cox < 0.05 else NAVY
        ax3.plot([lo, hi], [yi, yi], color=col, lw=1.6, zorder=2)
        ax3.scatter([hr], [yi], color=col, s=34, edgecolors="white", lw=0.5, zorder=4)
        ax3.text(hi + 0.05, yi, f"HR={hr:.2f} (P={p_cox:.3f})\nPH P={p_ph:.2f}",
                 va="center", ha="left", fontsize=5.5,
                 color=CRIMSON if p_ph < 0.05 else "#333333")
    lbls = [f"{r['cohort'].replace('_tumour','').replace('_COADREAD','')}\n{r['model'].replace('_',' ')}" for _, r in dcox.iterrows()]
    ax3.set_yticks(y3)
    ax3.set_yticklabels(lbls, fontsize=6.0)
    ax3.tick_params(axis="y", length=0)
    ax3.set_xlim(0.76, 3.28)
    ax3.grid(axis="x", color="#ECECEC", lw=0.5, zorder=0); ax3.set_axisbelow(True)
    ax3.set_xlabel("Cox HR per SD SERPING1\n(with Schoenfeld PH P)", fontsize=7.3)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)
    ax3.text(-0.22, 1.09, "c", transform=ax3.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")
    ax3.set_title("Multivariable Cox & PH Test", fontsize=8.0, fontweight="bold", pad=8)

    fig.suptitle("Depth-Normalized Single-Cell Pseudo-Bulk (CP10k) & Multivariable Cox Proportional-Hazards Audit",
                 fontsize=9.1, fontweight="bold", y=0.965)
    out_pdf = FIGS / "Fig17_cp10k_pseudobulk_and_ph_audit.pdf"
    out_png = FIGS / "Fig17_cp10k_pseudobulk_and_ph_audit.png"
    fig.savefig(out_pdf, dpi=300)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"Saved {out_pdf.name} and {out_png.name}")


if __name__ == "__main__":
    build_fig16()
    build_fig17()
