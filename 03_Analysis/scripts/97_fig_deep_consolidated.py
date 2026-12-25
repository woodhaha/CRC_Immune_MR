#!/usr/bin/env python3
"""97_fig_deep_consolidated.py

Renders two consolidated, ACS JPR dual-column (183 mm) 4-panel deep-data
supplementary figures combining all 4 unplotted quantitative datasets:

  1. Fig18_proteome_pav_and_v480m_anatomy.{pdf,png}  (Figure S11)
     (a) Canonical-transcript VEP consequence breakdown across 1,069 deduplicated CKB
         cis-pQTLs stratified by European LC-MS MSPA coverage (<0.2 / 0.2-0.8 / >=0.8 / Unscored).
     (b) Four-quadrant scatter of all 121 multi-aptamer CKB proteins
         (Aptamer 1 log(OR) vs Aptamer 2 log(OR)), highlighting the 22 opposite-sign
         pairs (Q2/Q4, 63.6% direct canonical PAV vs 25.3% in concordant pairs; Fisher OR = 5.18, P = 9.06e-4).
     (c) Linear residue-by-residue C-alpha conformational displacement profile
         along C1-INH (PDB 5DU3 [Val458] vs PDB 2OAY [Met458], residues 101-476),
         marking the serpin core (RMSD 2.14 A), RCL P1 Arg466 (52.9 A), buried s4B
         V480M (1.30 A, rASA 2.59%), and aligned C-terminal tail (12.41 A).
     (d) V480M (Val458) 5 A buried core packing network: exact heavy-atom
         (2.73-4.58 A) and C-alpha (4.35-10.07 A) distances for all 10 tertiary contacts.

  2. Fig19_compartment_power_and_diagnostics.{pdf,png}  (Figure S14; merges Plans A + D)
     (a) GTEx v10 multi-tissue cis-eQTL forest across Whole Blood (n=800, P=1.4e-8)
         vs Liver (261), Colon Transverse (478), Colon Sigmoid (418), and Cultured
         Fibroblasts (649) for all three tagging variants (rs4926, rs34052104, rs28362951).
     (b) Trans-ancestry statistical power & equivalence curves for rs4926-A across
         Pure EUR (78,473 cases), Trans-ancestry (100,204), Deconvolved EAS (21,731),
         and BBJ (8,305), with 80% power line, EUR upper equivalence bound (1.026),
         Deconvolved EAS point (1.034), and BBJ discovery (1.115; Cochran Q P_het = 0.272).
     (c) Patient-level paired Normal -> Tumour log1p(CP10k) slopegraphs:
         GSE178341 Endothelium (21/21 [100%] down, P = 9.5e-7), Macrophage
         (17/21 [81%] up, P = 0.024), and GSE144735 Stromal (5/5 [100%] down, P = 0.0625).
     (d) Grambsch-Therneau scaled Schoenfeld residual beta(t) smooth trajectories
         with 95% CI from R survival::cox.zph across TCGA OS (P_PH = 0.83),
         GSE39582 multivariable OS (P_PH = 0.70), and GSE14333 DFS (P_PH = 0.013).
"""
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import C, panel_label, save, fmt_p

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Analysis" / "data"

INK = C["ink"]
GRID = "#ECECEC"
CRIMSON = "#B2182B"
TEAL = "#0F766E"
NAVY = "#1E3A5F"
BLUE = C["protect"]
RED = C["risk"]
AMBER = C["hl"]
SLATE = "#7A869A"


def build_fig18():
    """Figure S13: Proteome-wide VEP/Multi-Aptamer PAV + C1-INH V480M Structural Anatomy."""
    audit = pd.read_csv(DATA / "ckb_988_variant_vep_pav_audit.tsv", sep="\t")
    audit = audit.sort_values("pval").drop_duplicates(subset=["protein", "aptamer"], keep="first")
    assert len(audit) >= 1000, f"Expected >=1000 deduplicated aptamers, got {len(audit)}"

    multi = pd.read_csv(DATA / "ckb_58_multiaptamer_anatomy.tsv", sep="\t")
    assert len(multi) >= 100, f"Expected >=100 multi-aptamer proteins, got {len(multi)}"

    ca = pd.read_csv(DATA / "serping1_5du3_vs_2oay_ca_coords.tsv", sep="\t").sort_values("mature_resseq")
    contacts = pd.read_csv(DATA / "serping1_v480m_structural_contacts.tsv", sep="\t")
    tert = contacts[contacts["is_seq_neighbor"] == 0].sort_values("min_heavy_atom_dist_A", ascending=False).copy()
    assert len(tert) == 10, f"Expected 10 tertiary contacts, got {len(tert)}"

    fig = plt.figure(figsize=(7.20, 6.55), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.42, wspace=0.34,
                           left=0.115, right=0.975, top=0.945, bottom=0.085)

    # =========================================================================
    # Panel a: 978 CKB cis-pQTL VEP Consequence x European LC-MS MSPA Coverage
    # =========================================================================
    ax1 = fig.add_subplot(gs[0, 0])

    def _vep_bucket(r):
        if int(r["same_gene_pav"]) == 1:
            return "Direct coding PAV\n(same gene, canon.)"
        if int(r["any_gene_pav"]) == 1:
            return "Coding PAV\n(other gene, canon.)"
        if int(r.get("same_gene_pav_any_tx", 0)) == 1:
            return "Non-canonical PAV\n(same gene)"
        c = str(r["most_severe_consequence"])
        if "synonymous" in c or "UTR" in c or "splice_region" in c:
            return "Synonymous / UTR\n/ splice region"
        if "intron" in c:
            return "Intronic"
        if "upstream" in c or "downstream" in c or "regulatory" in c or "TF_" in c:
            return "Regulatory /\nflanking"
        return "Intergenic / other"

    audit["vep_cat"] = audit.apply(_vep_bucket, axis=1)
    cat_order = [
        "Direct coding PAV\n(same gene, canon.)",
        "Intronic",
        "Synonymous / UTR\n/ splice region",
        "Regulatory /\nflanking",
        "Non-canonical PAV\n(same gene)",
        "Coding PAV\n(other gene, canon.)",
        "Intergenic / other",
    ]
    mspa_order = ["lt0.2", "mid", "ge0.8", "unscored"]
    mspa_lbl = {
        "lt0.2": "MSPA < 0.2 (epitope)",
        "mid": "0.2 ≤ MSPA < 0.8",
        "ge0.8": "MSPA ≥ 0.8 (abundance)",
        "unscored": "Unscored in EUR MSPA",
    }
    mspa_col = {"lt0.2": RED, "mid": AMBER, "ge0.8": BLUE, "unscored": "#CBD5E1"}

    y1 = np.arange(len(cat_order))[::-1]
    totals = []
    for yi, cat in zip(y1, cat_order):
        sub = audit[audit["vep_cat"] == cat]
        left = 0
        for mc in mspa_order:
            cnt = int((sub["mspa_class"] == mc).sum())
            if cnt > 0:
                ax1.barh(yi, cnt, left=left, height=0.62, color=mspa_col[mc],
                         edgecolor="white", lw=0.45, zorder=2)
            left += cnt
        totals.append(left)
        pct = 100.0 * left / len(audit)
        ax1.text(left + 7, yi, f"{left} ({pct:.1f}%)", va="center", ha="left",
                 fontsize=6.6, fontweight="bold" if "Direct coding" in cat else "normal",
                 color=CRIMSON if "Direct coding" in cat else INK)

    n_unscored = int((audit["mspa_class"] == "unscored").sum())
    ax1.set_yticks(y1)
    ax1.set_yticklabels(cat_order, fontsize=6.5)
    ax1.tick_params(axis="y", length=0)
    ax1.set_xlim(0, max(totals) * 1.34)
    ax1.set_xlabel(f"CKB cis-pQTL aptamers (n = {len(audit):,} deduplicated)", fontsize=7.6)
    ax1.set_title("VEP consequence & EUR MSPA coverage", fontsize=8.4, pad=9)
    ax1.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax1.set_axisbelow(True)
    ax1.legend(handles=[mpatches.Patch(color=mspa_col[m], label=mspa_lbl[m]) for m in mspa_order],
               loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.95, fontsize=5.8, handlelength=1.0, borderpad=0.30)
    ax1.text(0.97, 0.50, f"{n_unscored}/{len(audit)} ({100*n_unscored/len(audit):.1f}%)\nunscored in EUR MSPA",
             transform=ax1.transAxes, ha="right", va="center", fontsize=6.2, style="italic",
             color="#475569", bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#CBD5E1", alpha=0.92))
    panel_label(ax1, "a", x=-0.30, y=1.12)

    # =========================================================================
    # Panel b: All 58 Multi-Aptamer Proteins 4-Quadrant Scatter (log OR1 vs OR2)
    # =========================================================================
    ax2 = fig.add_subplot(gs[0, 1])
    b1 = np.log(multi["apt1_OR"].astype(float).values)
    b2 = np.log(multi["apt2_OR"].astype(float).values)
    opp = multi["opposite_sign"].astype(int).values == 1
    pav = multi["any_same_gene_pav"].astype(int).values == 1
    n_pav = int(pav.sum())
    n_nopav = int((~pav).sum())

    lim = max(np.max(np.abs(b1)), np.max(np.abs(b2))) * 1.18
    lim = max(lim, 0.36)
    # Soft tint on opposite-sign quadrants Q2 & Q4
    ax2.fill_between([-lim, 0], 0, lim, color="#FEF2F2", alpha=0.75, zorder=0)
    ax2.fill_between([0, lim], -lim, 0, color="#FEF2F2", alpha=0.75, zorder=0)
    ax2.axhline(0, color="#64748B", ls="--", lw=0.8, zorder=1)
    ax2.axvline(0, color="#64748B", ls="--", lw=0.8, zorder=1)
    ax2.plot([-lim, lim], [-lim, lim], color="#CBD5E1", ls=":", lw=0.8, zorder=1)

    # Plot non-PAV then direct canonical PAV on top (100% symmetric with Fisher test)
    ax2.scatter(b1[~pav], b2[~pav], s=26, color=SLATE, alpha=0.75, edgecolors="white",
                lw=0.45, zorder=3, label=f"No direct PAV (n = {n_nopav})")
    ax2.scatter(b1[pav], b2[pav], s=36, color=CRIMSON, alpha=0.92, edgecolors="black",
                lw=0.45, zorder=4, label=f"Direct canonical PAV (n = {n_pav})")

    # Highlight SERPING1 specifically with star overlay
    serp_idx = np.where(multi["protein"].values == "SERPING1")[0][0]
    ax2.scatter([b1[serp_idx]], [b2[serp_idx]], s=90, marker="*", color=AMBER,
                edgecolors="black", lw=0.55, zorder=6, label="SERPING1 (LD V480M)")

    # Non-overlapping annotations for top opposite-sign proteins
    ann_map = {
        "SERPING1": (12, -16, AMBER, "bold"),
        "AFM": (-34, 12, CRIMSON, "bold"),
        "AMIGO2": (-38, 16, CRIMSON, "normal"),
        "SERPINA10": (12, -22, CRIMSON, "normal"),
        "FCN3": (-36, 14, CRIMSON, "normal"),
    }
    for idx, r in multi.iterrows():
        g = r["protein"]
        if g in ann_map:
            dx, dy, col, fw = ann_map[g]
            ax2.annotate(g, (b1[idx], b2[idx]), textcoords="offset points", xytext=(dx, dy),
                         fontsize=6.2, fontweight=fw, color=col,
                         bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.86),
                         arrowprops=dict(arrowstyle="-", color=col, lw=0.6), zorder=7)

    ax2.set_xlim(-lim, lim)
    ax2.set_ylim(-lim, lim)
    ax2.set_xlabel("Aptamer 1 log(OR) for BBJ CRC", fontsize=7.6)
    ax2.set_ylabel("Aptamer 2 log(OR) for BBJ CRC", fontsize=7.6)
    ax2.set_title("121 multi-aptamer proteins: sign-flip quadrants", fontsize=8.4, pad=9)
    ax2.grid(color=GRID, lw=0.45, zorder=0); ax2.set_axisbelow(True)
    ax2.text(0.03, 0.96, "Opposite-sign (Q2/Q4): 22/121 (18.2%)\nCanonical PAV: 14/22 vs 25/99\n" + r"Fisher OR = 5.18, $P = 9.1\times10^{-4}$",
             transform=ax2.transAxes, va="top", ha="left", fontsize=6.0, fontweight="bold", color=CRIMSON,
             bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#F1C4C4", alpha=0.94), zorder=8)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.94, fontsize=6.0, handletextpad=0.35, borderpad=0.30)
    panel_label(ax2, "b", x=-0.20, y=1.12)

    # =========================================================================
    # Panel c: C1-INH Residue-by-Residue Conformational Displacement (5DU3 vs 2OAY)
    # =========================================================================
    ax3 = fig.add_subplot(gs[1, 0])
    res = ca["mature_resseq"].values
    sh = ca["ca_shift_5du3_vs_2oay_A"].values

    # Functional region bands (mature numbering: RCL 430-450, s1C 455-461, C-term gate 462-476)
    ax3.axvspan(430, 450, color="#DBEAFE", alpha=0.75, lw=0, zorder=0)
    ax3.axvspan(455, 461, color="#FEE2E2", alpha=0.85, lw=0, zorder=0)
    ax3.axvspan(462, 476, color="#CCFBF1", alpha=0.80, lw=0, zorder=0)
    ax3.axhline(2.14, color=SLATE, ls="--", lw=0.85, zorder=1)
    ax3.text(106, 3.6, "Serpin-core RMSD = 2.14 Å", fontsize=6.1, color="#475569",
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85))

    ax3.fill_between(res, 0, sh, color="#94A3B8", alpha=0.22, zorder=1)
    ax3.plot(res, sh, color=NAVY, lw=1.15, zorder=2)

    # Highlight key residues: P1 Arg444 (precursor 466), V480M Val458 (precursor 480), C-gate max
    r_rcl = ca[ca["mature_resseq"] == 444].iloc[0]
    r_v480 = ca[ca["mature_resseq"] == 458].iloc[0]
    gate_sub = ca[ca["mature_resseq"] >= 462]
    r_gate = gate_sub.loc[gate_sub["ca_shift_5du3_vs_2oay_A"].idxmax()]

    ax3.scatter([r_rcl["mature_resseq"]], [r_rcl["ca_shift_5du3_vs_2oay_A"]],
                s=46, marker="D", color=NAVY, edgecolors="white", lw=0.6, zorder=5)
    ax3.scatter([r_v480["mature_resseq"]], [r_v480["ca_shift_5du3_vs_2oay_A"]],
                s=85, marker="*", color=CRIMSON, edgecolors="black", lw=0.5, zorder=6)
    ax3.scatter([r_gate["mature_resseq"]], [r_gate["ca_shift_5du3_vs_2oay_A"]],
                s=42, marker="o", color=TEAL, edgecolors="white", lw=0.6, zorder=5)

    ax3.annotate(f"RCL P1 Arg466\n({r_rcl['ca_shift_5du3_vs_2oay_A']:.1f} Å insertion)",
                 xy=(r_rcl["mature_resseq"], r_rcl["ca_shift_5du3_vs_2oay_A"]),
                 xytext=(245, 51.0), fontsize=6.2, fontweight="bold", color=NAVY,
                 bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#BFDBFE", alpha=0.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22", color=NAVY, lw=0.75))
    ax3.annotate(f"C-term tail (474–476)\n(max {r_gate['ca_shift_5du3_vs_2oay_A']:.1f} Å)",
                 xy=(r_gate["mature_resseq"], r_gate["ca_shift_5du3_vs_2oay_A"]),
                 xytext=(245, 29.0), fontsize=6.1, fontweight="bold", color=TEAL,
                 bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#99F6E4", alpha=0.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22", color=TEAL, lw=0.75))
    ax3.annotate(f"s4B V480M (Val458)\n{r_v480['ca_shift_5du3_vs_2oay_A']:.2f} Å (rASA 2.6%)",
                 xy=(r_v480["mature_resseq"], r_v480["ca_shift_5du3_vs_2oay_A"]),
                 xytext=(155, 14.5), fontsize=6.1, fontweight="bold", color=CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.20", fc="#FEF2F2", ec="#FCA5A5", alpha=0.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22", color=CRIMSON, lw=0.75))

    ax3.set_xlim(98, 482)
    ax3.set_ylim(0, 62)
    ax3.set_xlabel("Mature C1-INH residue position (PDB 5DU3 / 2OAY)", fontsize=7.6)
    ax3.set_ylabel(r"$\Delta C\alpha$ displacement (Å)", fontsize=7.6)
    ax3.set_title("Active (5DU3) vs latent (2OAY) backbone shift", fontsize=8.4, pad=9)
    ax3.grid(axis="y", color=GRID, lw=0.5, zorder=0); ax3.set_axisbelow(True)
    panel_label(ax3, "c", x=-0.22, y=1.12)

    # =========================================================================
    # Panel d: V480M (Val458) 5 A Hydrophobic Pocket — 10 Tertiary Contacts
    # =========================================================================
    ax4 = fig.add_subplot(gs[1, 1])
    y4 = np.arange(len(tert))
    for i in range(len(tert)):
        if i % 2 == 0:
            ax4.axhspan(i - 0.45, i + 0.45, color="#F7F8FA", lw=0, zorder=0)

    d_heavy = tert["min_heavy_atom_dist_A"].values
    d_ca = tert["ca_dist_A"].values
    res_lbls = [f"{r['resname'].capitalize()}{int(r['precursor_resseq'])} (m{int(r['mature_resseq'])})"
                for _, r in tert.iterrows()]

    ax4.axvline(4.0, color=AMBER, ls="--", lw=0.85, zorder=1)
    ax4.axvline(5.0, color=SLATE, ls=":", lw=0.85, zorder=1)
    ax4.text(3.92, 9.75, "4.0 Å shell", fontsize=5.8, color=AMBER,
             va="bottom", ha="right", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.90))
    ax4.text(5.08, 9.75, "5.0 Å cutoff", fontsize=5.8, color="#64748B",
             va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.90))

    for yi, (dh, dc) in enumerate(zip(d_heavy, d_ca)):
        ax4.plot([dh, dc], [yi, yi], color="#CBD5E1", lw=1.25, zorder=2)
    ax4.scatter(d_heavy, y4, s=42, color=CRIMSON, edgecolors="white", lw=0.55, zorder=4,
                label="Min heavy-atom distance (Å)")
    ax4.scatter(d_ca, y4, s=34, marker="s", color=BLUE, edgecolors="white", lw=0.55, zorder=3,
                label=r"$C\alpha$–$C\alpha$ distance (Å)")
    for yi, dh in enumerate(d_heavy):
        ax4.text(dh - 0.22, yi, f"{dh:.2f}", va="center", ha="right", fontsize=6.0,
                 fontweight="bold" if dh < 3.8 else "normal", color=CRIMSON)

    ax4.set_yticks(y4)
    ax4.set_yticklabels(res_lbls, fontsize=6.4)
    ax4.tick_params(axis="y", length=0)
    ax4.set_xlim(1.6, 11.4)
    ax4.set_ylim(-0.6, len(tert) + 0.55)
    ax4.set_xlabel("Distance to Val480 (mature Val458) in PDB 5DU3 (Å)", fontsize=7.6)
    ax4.set_title("Buried s4B pocket: 10 contacts ≤ 5 Å", fontsize=8.4, pad=9)
    ax4.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax4.set_axisbelow(True)
    ax4.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.94, fontsize=5.9, handletextpad=0.35, borderpad=0.30)
    ax4.text(0.97, 0.96, "+22.9 Å³ Val→Met volume\n8 SC hydrophobic ≤ 5 Å\n+ Val356 β-H-bond (2.73 Å)",
             transform=ax4.transAxes, ha="right", va="top", fontsize=5.9, fontweight="bold", color=INK,
             bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#F1C4C4", alpha=0.94))
    panel_label(ax4, "d", x=-0.26, y=1.12)

    save(fig, "Fig18_proteome_pav_and_v480m_anatomy", target_width_mm=183.0)
    print("Saved Fig18_proteome_pav_and_v480m_anatomy.{pdf,png}")


def build_fig19():
    """Figure S14: GTEx Tissue Specificity, Power/Equivalence Bounds, Paired Slopegraphs & Schoenfeld PH."""
    gtex = pd.read_csv(DATA / "gtex_v10_serping1_tissues.tsv", sep="\t")
    pwr = pd.read_csv(DATA / "rs4926_power_equivalence.tsv", sep="\t")
    eur_df = pd.read_csv(DATA / "eur_and_deconvolved_eas_mr.tsv", sep="\t")
    paired = pd.read_csv(DATA / "serping1_cp10k_paired_patients.tsv", sep="\t")
    schoen = pd.read_csv(DATA / "serping1_schoenfeld_curves.tsv", sep="\t")

    fig = plt.figure(figsize=(7.20, 7.35), dpi=300)
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.50, wspace=0.34,
                           left=0.125, right=0.975, top=0.90, bottom=0.075)

    # =========================================================================
    # Panel a: GTEx v10 Multi-Tissue cis-eQTL Forest (rs4926 / rs34052104 / rs28362951)
    # =========================================================================
    ax1 = fig.add_subplot(gs[0, 0])
    tissues = [
        ("Whole_Blood", "Whole blood\n(n = 800)"),
        ("Liver", "Liver\n(n = 261)"),
        ("Colon_Transverse", "Colon transverse\n(n = 478)"),
        ("Colon_Sigmoid", "Colon sigmoid\n(n = 418)"),
        ("Cells_Cultured_fibroblasts", "Cultured fibroblasts\n(n = 649)"),
    ]
    y1 = np.arange(len(tissues))[::-1]
    ax1.axvline(0.0, color="#64748B", ls="--", lw=0.9, zorder=1)

    # Plot rs4926 (primary V480M, solid) + rs28362951 (eQTLGen lead, open offset)
    for idx, (yi, (tkey, tlbl)) in enumerate(zip(y1, tissues)):
        if idx == 0:
            ax1.axhspan(yi - 0.45, yi + 0.45, color="#FEF2F2", lw=0, zorder=0)
        elif idx % 2 == 0:
            ax1.axhspan(yi - 0.45, yi + 0.45, color="#F7F8FA", lw=0, zorder=0)
        r49 = gtex[(gtex["rsid"] == "rs4926") & (gtex["tissue"] == tkey)].iloc[0]
        r28 = gtex[(gtex["rsid"] == "rs28362951") & (gtex["tissue"] == tkey)].iloc[0]
        for dy, r, mk, col, mfc in ((0.12, r49, "o", CRIMSON if idx == 0 else NAVY, CRIMSON if idx == 0 else NAVY),
                                    (-0.12, r28, "s", AMBER if idx == 0 else SLATE, "white")):
            nes, se = float(r["nes"]), float(r["se"])
            ax1.errorbar(nes, yi + dy, xerr=1.96 * se, fmt=mk, color=col, ecolor=col,
                         mfc=mfc, mec=col, elinewidth=1.2, ms=5.0, capsize=2.4, zorder=3)
        pv = float(r49["pvalue"])
        p_txt = fmt_p(pv)
        ax1.text(0.352, yi, p_txt, va="center", ha="right", fontsize=6.5,
                 fontweight="bold" if pv < 1e-5 else "normal",
                 color=CRIMSON if pv < 1e-5 else INK)

    ax1.set_yticks(y1)
    ax1.set_yticklabels([t[1] for t in tissues], fontsize=6.8)
    ax1.get_yticklabels()[0].set_fontweight("bold")
    ax1.tick_params(axis="y", length=0)
    ax1.set_xlim(-0.10, 0.365)
    ax1.set_ylim(-1.35, len(tissues) - 0.35)
    ax1.set_xlabel("GTEx v10 cis-eQTL NES (95% CI)", fontsize=7.6)
    ax1.set_title("GTEx v10 multi-tissue cis-eQTL specificity", fontsize=8.4, pad=9)
    ax1.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax1.set_axisbelow(True)
    ax1.legend(handles=[
        Line2D([], [], marker="o", color=NAVY, mfc=NAVY, ms=4.8, lw=1.2, label="rs4926 / rs34052104"),
        Line2D([], [], marker="s", color=SLATE, mfc="white", ms=4.6, lw=1.2, label="rs28362951 (eQTLGen)"),
    ], loc="lower center", ncol=2, frameon=True, facecolor="#FAFAFA", edgecolor="#E2E5EA",
       framealpha=0.95, fontsize=5.7, columnspacing=0.8, handletextpad=0.35, borderpad=0.26)
    panel_label(ax1, "a", x=-0.34, y=1.12)

    # =========================================================================
    # Panel b: Trans-Ancestry Statistical Power & Equivalence Curves (rs4926-A)
    # =========================================================================
    ax2 = fig.add_subplot(gs[0, 1])
    or_grid = np.linspace(1.001, 1.14, 200)
    z_crit = stats.norm.isf(0.025)

    cohort_cfg = [
        ("EUR_78473cases", "Pure EUR (78,473 cases)", BLUE, "-", 1.8),
        ("TransAncestry_100204cases", "Trans-ancestry (100,204)", NAVY, "--", 1.4),
        ("EAS_deconv_21731cases", "Deconvolved EAS (21,731)", AMBER, "-", 1.8),
        ("BBJ_8305cases", "BBJ discovery (8,305)", CRIMSON, ":", 1.6),
    ]
    for cid, lbl, col, ls, lw in cohort_cfg:
        r = pwr[pwr["cohort"] == cid].iloc[0]
        se = float(r["se"])
        ncp = np.abs(np.log(or_grid)) / se
        power_pct = 100.0 * (stats.norm.sf(z_crit - ncp) + stats.norm.cdf(-z_crit - ncp))
        ax2.plot(or_grid, power_pct, color=col, ls=ls, lw=lw, label=lbl, zorder=3)

    ax2.axhline(80, color="#94A3B8", ls="--", lw=0.8, zorder=1)
    ax2.text(1.138, 81.5, "80% power", ha="right", va="bottom", fontsize=6.0, color="#64748B")

    # Key vertical markers: EUR upper CI (1.0258), Deconvolved EAS (1.0339), BBJ (1.1154)
    ax2.axvline(1.0258, color=BLUE, ls=":", lw=1.0, zorder=2)
    ax2.axvline(1.0339, color=AMBER, ls=":", lw=1.0, zorder=2)
    ax2.axvline(1.1154, color=CRIMSON, ls=":", lw=1.0, zorder=2)

    ax2.annotate("EUR 95% upper\nOR = 1.026", xy=(1.0258, 92), xytext=(1.045, 92),
                 fontsize=5.8, fontweight="bold", color=BLUE, va="center",
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#BFDBFE", alpha=0.94),
                 arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.65))
    ax2.annotate("BBJ discovery\nOR = 1.115\n(100% pwr in\ndeconv. EAS)",
                 xy=(1.1154, 99.9), xytext=(1.080, 52),
                 fontsize=5.8, fontweight="bold", color=CRIMSON, ha="center",
                 bbox=dict(boxstyle="round,pad=0.18", fc="#FEF2F2", ec="#F1C4C4", alpha=0.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.20", color=CRIMSON, lw=0.7))

    het = eur_df[(eur_df["analysis"] == "heterogeneity") & (eur_df["outcome"] == "EAS_deconv_vs_EUR")].iloc[0]
    ax2.text(0.97, 0.05, f"Deconv. EAS: OR = 1.034 (P = 0.101)\nvs EUR: Q = 1.21, P_het = {float(het['P']):.3f}",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=5.8, color=INK,
             bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#E2E5EA", alpha=0.94))

    ax2.set_xlim(1.00, 1.142)
    ax2.set_ylim(0, 106)
    ax2.set_xlabel("True per-allele CRC odds ratio (rs4926-A)", fontsize=7.6)
    ax2.set_ylabel("Statistical power at α = 0.05 (%)", fontsize=7.6)
    ax2.set_title("Power & equivalence bounds across ancestries", fontsize=8.4, pad=9)
    ax2.grid(color=GRID, lw=0.5, zorder=0); ax2.set_axisbelow(True)
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.30), frameon=True,
               facecolor="white", edgecolor="#E2E5EA", framealpha=0.95, fontsize=5.7, borderpad=0.28)
    panel_label(ax2, "b", x=-0.18, y=1.12)

    # =========================================================================
    # Panel c: Patient-Level Paired Normal -> Tumour CP10k Slopegraphs (3 mini-subpanels)
    # =========================================================================
    sub_gs = gs[1, 0].subgridspec(1, 3, wspace=0.28)
    slope_specs = [
        ("GSE178341", "Endothelium", "GSE178341\nEndothelium", TEAL, "21/21 down\n" + r"$P = 9.5\times10^{-7}$"),
        ("GSE178341", "Macrophage", "GSE178341\nMacrophage", CRIMSON, "17/21 up\n" + r"$P = 0.024$"),
        ("GSE144735", "Stromal", "GSE144735\nStromal", TEAL, "5/5 down\n" + r"$P = 0.063$"),
    ]
    sub_axes = []
    for k, (atl, comp, ttl, main_col, stat_lbl) in enumerate(slope_specs):
        axc = fig.add_subplot(sub_gs[0, k])
        sub_axes.append(axc)
        dfp = paired[(paired["atlas"] == atl) & (paired["compartment"] == comp)]
        vn = dfp["normal_cp10k"].values
        vt = dfp["tumour_cp10k"].values
        for a_, b_ in zip(vn, vt):
            lcol = CRIMSON if b_ > a_ else TEAL
            axc.plot([0, 1], [a_, b_], color=lcol, lw=0.9, alpha=0.50, zorder=2)
            axc.scatter([0, 1], [a_, b_], s=10, color=lcol, alpha=0.65, edgecolors="none", zorder=3)
        # Median bold trajectory
        mn, mt = float(np.median(vn)), float(np.median(vt))
        axc.plot([0, 1], [mn, mt], color=INK, lw=2.2, zorder=5)
        axc.scatter([0, 1], [mn, mt], s=28, color=INK, edgecolors="white", lw=0.6, zorder=6)

        hi_y = max(np.max(vn), np.max(vt))
        axc.set_ylim(-0.05, hi_y * 1.38)
        axc.set_xlim(-0.22, 1.22)
        axc.set_xticks([0, 1])
        axc.set_xticklabels(["N", "T"], fontsize=7.2, fontweight="bold")
        axc.tick_params(axis="y", labelsize=6.5)
        axc.set_title(ttl, fontsize=7.0, fontweight="bold", pad=5)
        axc.text(0.5, 0.96, stat_lbl, transform=axc.transAxes, ha="center", va="top",
                 fontsize=5.8, fontweight="bold", color=main_col,
                 bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#E2E5EA", alpha=0.94))
        axc.grid(axis="y", color=GRID, lw=0.45, zorder=0); axc.set_axisbelow(True)
        if k == 0:
            axc.set_ylabel("Patient mean log1p(CP10k)", fontsize=7.6)
    # Shared title & panel label for Panel c
    panel_label(sub_axes[0], "c", x=-0.62, y=1.26)
    fig.text(0.305, 0.456, "Patient-level paired Normal → Tumour CP10k",
             ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=INK)

    # =========================================================================
    # Panel d: Grambsch-Therneau Scaled Schoenfeld Residual beta(t) Curves
    # =========================================================================
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.axhline(0.0, color="#64748B", ls="--", lw=0.85, zorder=1)

    ph_cfg = [
        ("TCGA_OS", "TCGA OS (P_PH = 0.83)", BLUE, "-"),
        ("GSE39582_OS", "GSE39582 multiv. OS (P_PH = 0.70)", TEAL, "--"),
        ("GSE14333_DFS", "GSE14333 DFS (P_PH = 0.013, violated)", CRIMSON, "-"),
    ]
    for cid, lbl, col, ls in ph_cfg:
        sub = schoen[schoen["cohort"] == cid].sort_values("time_months")
        t_m = sub["time_months"].values
        bh = sub["beta_hat"].values
        lo = sub["ci_lo"].values
        hi = sub["ci_hi"].values
        ax4.fill_between(t_m, lo, hi, color=col, alpha=0.14 if cid == "GSE14333_DFS" else 0.09, lw=0, zorder=2)
        ax4.plot(t_m, bh, color=col, ls=ls, lw=1.9 if cid == "GSE14333_DFS" else 1.45, label=lbl, zorder=4)

    ax4.annotate("Late-recurrence divergence:\nβ(t) rises after ~25 mo\n(non-proportional, P = 0.013)",
                 xy=(36, 0.90), xytext=(48, 1.32),
                 fontsize=5.9, fontweight="bold", color=CRIMSON,
                 bbox=dict(boxstyle="round,pad=0.20", fc="#FEF2F2", ec="#F1C4C4", alpha=0.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.20", color=CRIMSON, lw=0.75))

    ax4.set_xlim(0, 125)
    ax4.set_ylim(-1.25, 1.85)
    ax4.set_xlabel("Follow-up time (months)", fontsize=7.6)
    ax4.set_ylabel(r"Time-varying Cox $\beta(t)$ per SD SERPING1", fontsize=7.6)
    ax4.set_title("Schoenfeld proportional-hazards trajectories", fontsize=8.4, pad=9)
    ax4.grid(color=GRID, lw=0.5, zorder=0); ax4.set_axisbelow(True)
    ax4.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.95, fontsize=5.9, borderpad=0.30)
    panel_label(ax4, "d", x=-0.18, y=1.12)

    fig.suptitle("Tissue specificity, trans-ancestry equivalence bounds, paired single-cell trajectories, and PH diagnostics",
                 fontsize=9.3, fontweight="bold", y=0.975)
    save(fig, "Fig19_compartment_power_and_diagnostics", target_width_mm=183.0)
    print("Saved Fig19_compartment_power_and_diagnostics.{pdf,png}")


if __name__ == "__main__":
    build_fig18()
    build_fig19()
