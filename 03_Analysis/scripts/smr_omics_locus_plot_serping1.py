"""
Figure S9: Multi-omics LocusZoom view of the SERPING1 locus (chr11:57.20-57.60 Mb, hg19).

Panels (shared x-axis, hg19 chr11, continuous SERPING1 gene-span highlight):
  a) BBJ CRC GWAS -log10(P) colored by exact 1000G EAS LD (r^2 to V480M block)
  b) JCTF whole-blood SERPING1 cis-eQTL -log10(P) colored by exact 1000G EAS LD
     with top cis-eQTL rs11607122 highlighted & SMR/HEIDI summary
  c) CKB SomaScan plasma SERPING1 cis-pQTL -log10(P) on full unclipped scale
     (0-305; all 742 variants, V480M/rs4926 LD tower reaching -log10(P) = 283)
  d) Roadmap Epigenomics 15-state chromatin (7 editorial functional groups,
     13 representative epigenomes with clean row dividers)
  e) GRCh37 gene track (UCSC row packing, SERPING1 highlighted) + ChromHMM legend

All data are read directly from archived project files.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_style as ps

INK = ps.C["ink"]
MUTED = "#5A626E"
GRID = "#EAEFF4"
BLUE = "#2B6CB0"
CRIMSON = "#D73027"
SPAN_BG = "#FFF5E8"

ROOT = Path(__file__).resolve().parent.parent.parent
GWAS_F = ROOT / "03_Analysis/data/bbj_serping1_locus.tsv"
EQTL_F = ROOT / "03_Analysis/data/jctf2024_serping1_cis_eqtl.tsv"
PQTL_F = ROOT / "03_Analysis/data/coloc_serping1.tsv"
LD_POS_F = ROOT / "03_Analysis/data/coloc_ld_clean_positions.txt"
LD_BIN_F = ROOT / "03_Analysis/data/coloc_ld_clean.bin"
RDMAP = ROOT / "03_Analysis/data/roadmap"
OUT = "serping1_omics_locus_plot"

LO, HI = 57_200_000, 57_600_000  # hg19, 400 kb centred on SERPING1
SERP_S, SERP_E = 57_364_860, 57_382_326

# Classic Nature Genetics 5-bin LocusZoom LD r^2 palette
LD_BINS = [
    (0.8, 1.01, "#D73027", r"$r^2 \geq 0.8$"),
    (0.6, 0.80, "#F46D43", "0.6–0.8"),
    (0.4, 0.60, "#FDB863", "0.4–0.6"),
    (0.2, 0.40, "#74ADD1", "0.2–0.4"),
    (-1., 0.20, "#C7CFD9", "< 0.2"),
]

GENES = [
    (57001051, 57004709, "APLNR", -1),
    (57067112, 57092426, "TNKS1BP1", -1),
    (57093459, 57103351, "SSRP1", -1),
    (57105848, 57138073, "P2RX3", 1),
    (57144242, 57148623, "PRG3", -1),
    (57154267, 57158130, "PRG2", -1),
    (57174427, 57195053, "SLC43A3", -1),
    (57228022, 57245007, "RTN4RL2", 1),
    (57252007, 57283259, "SLC43A1", -1),
    (57295936, 57298276, "TIMM10", -1),
    (57308979, 57318108, "SMTNL1", 1),
    (57319129, 57335757, "UBE2L6", -1),
    (57364860, 57382326, "SERPING1", 1),
    (57408671, 57408759, "MIR130A", 1),
    (57412560, 57417417, "YPEL4", -1),
    (57416465, 57429340, "CLP1", 1),
    (57435219, 57468659, "ZDHHC5", 1),
    (57471186, 57479693, "MED19", -1),
    (57480072, 57508445, "TMX2", 1),
    (57508825, 57510986, "C11orf31", 1),
    (57510986, 57519253, "BTBD18", -1),
    (57520715, 57587018, "CTNND1", 1),
]


def pack_genes(genes, lo, hi, min_gap=20000):
    vis = sorted([g for g in genes if not (g[1] < lo or g[0] > hi)], key=lambda g: g[0])
    rows = []
    for g in vis:
        for row in rows:
            if g[0] > row[-1][1] + min_gap:
                row.append(g)
                break
        else:
            rows.append([g])
    return rows


GENE_ROWS = pack_genes(GENES, LO, HI)

# Editorial muted-nature ChromHMM 7-state palette
GROUPS = [
    ("Promoter",      "#C94A38", ["1_TssA", "2_TssAFlnk"]),
    ("Transcription", "#54A267", ["3_TxFlnk", "4_Tx", "5_TxWk"]),
    ("Enhancer",      "#E5A93B", ["6_EnhG", "7_Enh"]),
    ("Bivalent",      "#8D6CAB", ["10_TssBiv", "11_BivFlnk", "12_EnhBiv"]),
    ("Repressed",     "#A3ACB8", ["13_ReprPC", "14_ReprPCWk"]),
    ("Het/ZNF",       "#69A9D4", ["8_ZNF/Rpts", "9_Het"]),
    ("Quiescent",     "#F3F5F8", ["15_Quies"]),
]
STATE2GROUP = {s: gi for gi, (_, _, states) in enumerate(GROUPS) for s in states}

EPIGENOMES = [
    ("E003", "ESC"), ("E017", "iPSC"), ("E004", "ES-deriv"),
    ("E033", "Blood & T-cell"), ("E032", "HSC & B-cell"),
    ("E026", "Mesenchymal"), ("E096", "Epithelial"), ("E071", "Brain"),
    ("E107", "Muscle"), ("E095", "Heart"), ("E075", "Digestive"),
    ("E090", "Other"), ("E123", "ENCODE"),
]
KEY_TISSUES = {"Blood & T-cell", "Mesenchymal", "Epithelial", "Digestive"}


def load_ld_map(anchor_pos):
    """Exact 1000G EAS r^2 map {hg19_pos: r^2} relative to anchor_pos."""
    pos_list = [int(x.strip()) for x in LD_POS_F.read_text(encoding="utf-8").splitlines() if x.strip()]
    n = len(pos_list)
    mat = np.memmap(LD_BIN_F, dtype=np.float64, mode="r", shape=(n, n))
    idx = pos_list.index(anchor_pos)
    r2 = np.asarray(mat[idx, :], dtype=float) ** 2
    return {p: float(v) for p, v in zip(pos_list, r2) if LO <= p <= HI}


def load_by_header(fn, pos_col, p_col):
    """Read (pos, pval) by exact TSV column names to prevent index drift."""
    import csv
    out = []
    with open(fn, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            try:
                raw_pos = row[pos_col]
                pos = int(raw_pos.split(":")[1]) if ":" in raw_pos else int(float(raw_pos))
                pv = float(row[p_col])
            except (ValueError, KeyError, IndexError):
                continue
            if LO <= pos <= HI and pv > 0:
                out.append((pos, pv))
    return out


def load_chromatin(eid, nbins):
    segs = []
    with gzip.open(RDMAP / f"{eid}_15_coreMarks_mnemonics.bed.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[0] != "chr11":
                continue
            s, e = int(p[1]), int(p[2])
            if e <= LO or s >= HI:
                continue
            segs.append((max(s, LO), min(e, HI), p[3]))
    segs.sort()
    arr = np.full(nbins, STATE2GROUP["15_Quies"], dtype=int)
    for s, e, st in segs:
        i0 = (s - LO) // 200
        i1 = (e - LO + 199) // 200
        if st in STATE2GROUP:
            arr[i0:i1] = STATE2GROUP[st]
    return arr


def scatter_ld(ax, pts, ld_map, s_lo=7.5, s_hi=15.0):
    """Plot (pos, -log10 P) points sorted by ascending LD r^2 so high-LD peaks sit on top."""
    xs = np.array([p for p, _ in pts], dtype=float)
    ys = np.array([-np.log10(pv) for _, pv in pts], dtype=float)
    r2s = np.array([ld_map.get(p, -0.5) for p, _ in pts], dtype=float)

    # Plot bins from lowest r^2 to highest r^2
    for lo_r, hi_r, col, _ in reversed(LD_BINS):
        mask = (r2s >= lo_r) & (r2s < hi_r)
        if not np.any(mask):
            continue
        is_high = lo_r >= 0.6
        ax.scatter(
            xs[mask], ys[mask],
            s=s_hi if is_high else (11.0 if lo_r >= 0.2 else s_lo),
            c=col,
            alpha=0.94 if is_high else (0.85 if lo_r >= 0.2 else 0.72),
            edgecolors="white" if is_high else "none",
            linewidths=0.35 if is_high else 0.0,
            zorder=4 if is_high else (3 if lo_r >= 0.2 else 2),
        )


def main():
    gwas = load_by_header(GWAS_F, "POS", "P")
    pqtl = load_by_header(PQTL_F, "POS", "p_pqtl")
    eqtl = load_by_header(EQTL_F, "variant_id_hg19", "pval_nominal")
    print(f"in window: GWAS {len(gwas)}, pQTL {len(pqtl)}, eQTL {len(eqtl)}")

    pqtl_lead = min(pqtl, key=lambda x: x[1])
    eqtl_lead = min(eqtl, key=lambda x: x[1])
    gwas_lead = min(gwas, key=lambda x: x[1])
    ld_map = load_ld_map(pqtl_lead[0])

    print(f"GWAS lead pos={gwas_lead[0]}  -log10(P)={-np.log10(gwas_lead[1]):.2f}  r2={ld_map.get(gwas_lead[0], -1):.3f}")
    print(f"pQTL lead pos={pqtl_lead[0]}  -log10(P)={-np.log10(pqtl_lead[1]):.1f}")
    print(f"eQTL lead pos={eqtl_lead[0]}  -log10(P)={-np.log10(eqtl_lead[1]):.2f}  r2={ld_map.get(eqtl_lead[0], -1):.3f}")

    # Lookup p-value of pQTL lead in GWAS and eQTL tracks for cross-track diamond markers
    gwas_dict = dict(gwas)
    eqtl_dict = dict(eqtl)

    NBIN = (HI - LO) // 200
    nrows = len(EPIGENOMES)
    chrom = np.zeros((nrows, NBIN), dtype=int)
    for i, (eid, _) in enumerate(EPIGENOMES):
        chrom[i] = load_chromatin(eid, NBIN)

    mm = 1 / 25.4
    n_gene_rows = len(GENE_ROWS)
    fig = plt.figure(figsize=(176 * mm, 210 * mm), facecolor="white")
    gs = fig.add_gridspec(
        5, 1,
        height_ratios=[1.70, 1.18, 1.25, 1.68, 0.25 * n_gene_rows],
        hspace=0.13, left=0.145, right=0.975, top=0.972, bottom=0.095,
    )
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1], sharex=ax1)
    ax3 = fig.add_subplot(gs[2], sharex=ax1)
    ax4 = fig.add_subplot(gs[3], sharex=ax1)
    ax5 = fig.add_subplot(gs[4], sharex=ax1)

    # Continuous SERPING1 gene-span highlight across scatter + gene tracks
    for ax in (ax1, ax2, ax3, ax5):
        ax.axvspan(SERP_S, SERP_E, color=SPAN_BG, alpha=0.85, lw=0, zorder=0)

    # Vertical dashed lead guides across a, b, c
    for ax, al in ((ax1, 0.85), (ax2, 0.55), (ax3, 0.55)):
        ax.axvline(pqtl_lead[0], ls="--", c=CRIMSON, lw=1.05, alpha=al, zorder=1)
        ax.axvline(eqtl_lead[0], ls=":", c=BLUE, lw=1.15, alpha=al, zorder=1)

    # ==========================================================================
    # (a) BBJ CRC GWAS colored by 1000G EAS LD r^2 to V480M block
    # ==========================================================================
    scatter_ld(ax1, gwas, ld_map, s_lo=6.5, s_hi=15.0)
    ax1.axhline(-np.log10(5e-8), ls="--", c="#687382", lw=0.95, zorder=1)
    ax1.text(LO + 4000, -np.log10(5e-8) - 0.16, r"Genome-wide significance ($P = 5 \times 10^{-8}$)",
             va="top", ha="left", fontsize=6.4, color=MUTED, style="italic",
             bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88))

    # Highlight GWAS peak & V480M lead on GWAS track
    ax1.scatter([gwas_lead[0]], [-np.log10(gwas_lead[1])], marker="D", s=38,
                facecolor=CRIMSON, edgecolor=INK, lw=0.85, zorder=6)
    ax1.annotate(
        r"BBJ peak ($P = 8.4 \times 10^{-5}$)",
        (gwas_lead[0], -np.log10(gwas_lead[1])),
        xytext=(-14, 15), textcoords="offset points", ha="right", va="center",
        fontsize=6.5, fontweight="bold", color=INK,
        arrowprops=dict(arrowstyle="-", color=INK, lw=0.65),
        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#DFE4EA", alpha=0.92),
        zorder=7,
    )
    if pqtl_lead[0] in gwas_dict:
        ax1.scatter([pqtl_lead[0]], [-np.log10(gwas_dict[pqtl_lead[0]])], marker="D", s=30,
                    facecolor="#7B2CBF", edgecolor="white", lw=0.75, zorder=6)

    ax1.set_ylim(0, 7.9)
    ax1.set_yticks([0, 2, 4, 6])
    ax1.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    ax1.set_axisbelow(True)
    ax1.set_ylabel(r"CRC GWAS $-\log_{10}(P)$", fontsize=7.8)
    ax1.text(0.012, 0.78, "Colorectal cancer GWAS (BBJ, n = 167,691)", transform=ax1.transAxes,
             fontsize=7.0, fontweight="bold", color=INK, va="top",
             bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.86))

    # Compact LD r^2 + reference-line legend in upper-right open band
    h_ld = [Line2D([], [], marker="o", ls="", ms=4.8, mfc=col, mec="white", mew=0.4, label=lbl)
            for _, _, col, lbl in LD_BINS]
    h_lines = [
        Line2D([], [], ls="--", c=CRIMSON, lw=1.2, label="pQTL lead (V480M)"),
        Line2D([], [], ls=":", c=BLUE, lw=1.3, label="top eQTL (rs11607122)"),
    ]
    leg1 = ax1.legend(handles=h_ld, title=r"EAS LD ($r^2$ to V480M)", title_fontsize=6.1,
                      loc="upper right", bbox_to_anchor=(0.992, 0.90), ncol=5,
                      fontsize=5.9, frameon=True, facecolor="white", edgecolor="#DFE4EA",
                      framealpha=0.95, handletextpad=0.15, columnspacing=0.55, borderpad=0.28)
    ax1.add_artist(leg1)
    ax1.legend(handles=h_lines, loc="upper right", bbox_to_anchor=(0.992, 0.67), ncol=2,
               fontsize=6.0, frameon=True, facecolor="white", edgecolor="#DFE4EA",
               framealpha=0.94, handlelength=1.4, columnspacing=0.8, borderpad=0.25)

    ax1.tick_params(labelbottom=False)

    # ==========================================================================
    # (b) JCTF whole-blood cis-eQTL colored by 1000G EAS LD
    # ==========================================================================
    scatter_ld(ax2, eqtl, ld_map, s_lo=7.5, s_hi=16.0)
    ax2.scatter([eqtl_lead[0]], [-np.log10(eqtl_lead[1])], marker="*", s=145,
                facecolor=BLUE, edgecolor=INK, lw=0.75, zorder=7)
    ax2.annotate(
        r"rs11607122 ($P = 9.0 \times 10^{-7}$)",
        (eqtl_lead[0], -np.log10(eqtl_lead[1])),
        xytext=(12, -2), textcoords="offset points", ha="left", va="center",
        fontsize=6.4, fontweight="bold", color=BLUE,
        arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.65),
        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#D2E2F2", alpha=0.92),
        zorder=8,
    )
    if pqtl_lead[0] in eqtl_dict:
        ax2.scatter([pqtl_lead[0]], [-np.log10(eqtl_dict[pqtl_lead[0]])], marker="D", s=34,
                    facecolor="#7B2CBF", edgecolor="white", lw=0.75, zorder=6)

    ax2.set_ylim(0, 7.3)
    ax2.set_yticks([0, 2, 4, 6])
    ax2.set_ylabel(r"$-\log_{10}(P)$ eQTL", fontsize=7.8)
    ax2.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    ax2.set_axisbelow(True)
    ax2.text(0.012, 0.91, "SERPING1 whole-blood cis-eQTL (JCTF, n = 1,019)", transform=ax2.transAxes,
             fontsize=7.0, fontweight="bold", color=BLUE, va="top",
             bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.88))
    ax2.text(0.988, 0.91, r"SMR $P = 6.2 \times 10^{-3}$ · HEIDI $P = 0.35$",
             transform=ax2.transAxes, fontsize=6.4, color=MUTED, va="top", ha="right",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#DFE4EA", alpha=0.94))
    ax2.tick_params(labelbottom=False)

    # ==========================================================================
    # (c) CKB SomaScan plasma cis-pQTL — FULL UNCLIPPED SCALE (all 742 variants)
    # ==========================================================================
    scatter_ld(ax3, pqtl, ld_map, s_lo=7.0, s_hi=15.0)
    ax3.scatter([pqtl_lead[0]], [-np.log10(pqtl_lead[1])], marker="D", s=58,
                facecolor="#7B2CBF", edgecolor="white", lw=0.85, zorder=7)
    ax3.annotate(
        r"V480M / rs4926 LD tower (peak $-\log_{10} P = 283$; epitope binding)",
        (pqtl_lead[0], -np.log10(pqtl_lead[1])),
        xytext=(24, 14), textcoords="offset points", ha="left", va="center",
        fontsize=6.3, fontweight="bold", color=CRIMSON,
        arrowprops=dict(arrowstyle="-", color=CRIMSON, lw=0.7),
        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#F0CBC8", alpha=0.95),
        zorder=8,
    )

    ax3.set_ylim(-10, 360)
    ax3.set_yticks([0, 100, 200, 300])
    ax3.set_ylabel(r"$-\log_{10}(P)$ pQTL", fontsize=7.8)
    ax3.grid(axis="y", color=GRID, lw=0.55, zorder=0)
    ax3.set_axisbelow(True)
    ax3.text(0.012, 0.94, "SERPING1 plasma cis-pQTL (CKB SomaScan)",
             transform=ax3.transAxes, fontsize=7.0, fontweight="bold", color=CRIMSON, va="top",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.88))
    ax3.tick_params(labelbottom=False)

    # ==========================================================================
    # (d) Roadmap 15-state chromatin heatmap (refined editorial palette + dividers)
    # ==========================================================================
    cmap = ListedColormap([g[1] for g in GROUPS])
    ax4.imshow(chrom, aspect="auto", interpolation="nearest", cmap=cmap,
               extent=[LO, HI, nrows, 0], vmin=0, vmax=len(GROUPS) - 1, zorder=1)
    # Crisp white hairline dividers between epigenomes
    for r in range(1, nrows):
        ax4.axhline(r, color="white", lw=0.55, zorder=2)
    # Subtle SERPING1 gene-span guide lines on heatmap
    ax4.axvline(SERP_S, color=INK, lw=0.65, ls="--", alpha=0.55, zorder=3)
    ax4.axvline(SERP_E, color=INK, lw=0.65, ls="--", alpha=0.55, zorder=3)
    ax4.set_yticks(np.arange(nrows) + 0.5)
    ax4.set_yticklabels([e[1] for e in EPIGENOMES], fontsize=6.4, color=INK)
    for tick, (_, name) in zip(ax4.get_yticklabels(), EPIGENOMES):
        if name in KEY_TISSUES:
            tick.set_fontweight("bold")
    ax4.tick_params(axis="y", length=0, pad=3)
    ax4.set_ylabel("Chromatin state", fontsize=7.6)
    ax4.tick_params(labelbottom=False)

    # ==========================================================================
    # (e) GRCh37 Gene Track (UCSC row packing, SERPING1 highlighted)
    # ==========================================================================
    ystep = 0.20
    for ri, row in enumerate(GENE_ROWS):
        y = -ri * ystep
        for (s, e, name, strand) in row:
            mid = (s + e) / 2.0
            is_serp = (name == "SERPING1")
            gcol = CRIMSON if is_serp else "#3E4652"
            ax5.plot([s, e], [y, y], lw=3.2 if is_serp else 2.0, color=gcol,
                     solid_capstyle="butt", zorder=3 if is_serp else 2)
            hx = e if strand == 1 else s
            dx = 2600 if strand == 1 else -2600
            ax5.annotate("", xy=(hx + dx, y), xytext=(hx, y),
                         arrowprops=dict(arrowstyle="-|>", color=gcol,
                                         lw=1.1 if is_serp else 0.8),
                         zorder=3 if is_serp else 2)
            ax5.text(mid, y + 0.058, name, ha="center", va="bottom",
                     fontsize=6.2 if is_serp else 5.3,
                     fontweight="bold" if is_serp else "normal", color=gcol)
    ax5.set_ylim(-(n_gene_rows - 1) * ystep - 0.11, 0.15)
    ax5.set_yticks([])
    ax5.spines["left"].set_visible(False)
    ax5.set_xlim(LO, HI)
    ax5.set_xlabel("Chromosome 11 (Mb, hg19)", fontsize=8.3, labelpad=3)
    ax5.set_xticks(np.arange(57_200_000, 57_600_001, 100_000))
    ax5.set_xticklabels([f"{x/1e6:.2f}" for x in np.arange(57_200_000, 57_600_001, 100_000)], fontsize=7.5)

    # Pixel-exact left-rail aligned panel letters a-e
    for letter, ax in (("a", ax1), ("b", ax2), ("c", ax3), ("d", ax4), ("e", ax5)):
        bbox = ax.get_position()
        fig.text(0.015, bbox.y1 + 0.008, letter, fontsize=11, fontweight="bold",
                 va="top", ha="left", color=INK)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Tight ChromHMM legend cleanly below x-axis label
    leg = [Patch(facecolor=g[1], edgecolor="#99A2AE", linewidth=0.5, label=g[0]) for g in GROUPS]
    ax5.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.50, -0.42), ncol=7,
               fontsize=6.3, frameon=True, facecolor="#FAFBFD", edgecolor="#D8DFE8",
               borderpad=0.34, columnspacing=0.90, handlelength=1.05, handleheight=0.92)

    ps.save(fig, OUT, target_width_mm=176.0)
    print("saved", OUT)


if __name__ == "__main__":
    main()
