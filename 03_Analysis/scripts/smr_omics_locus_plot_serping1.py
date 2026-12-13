"""
Multi-panel omics locus plot for SERPING1 -> CRC (publication, EJE 174 mm).

Panels (shared x-axis, hg19 chr11):
  a) CRC GWAS -log10(P)   (BioBank Japan, Sakaue & Kanai 2020)
  b) SERPING1 eQTL -log10(P)  (Wang QS 2024 Nat Genet, Japan COVID-19 Task Force)
  c) SERPING1 pQTL -log10(P)  (China Kadoorie Biobank SomaScan — V480M/rs4926 block)
  d) Roadmap 15-state chromatin heatmap (13 representative epigenomes)
  e) gene track (GRCh37)

All data real. Style + export via plot_style (Arial, >=8 pt, 174 mm, PDF+PNG).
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

# Okabe-Ito colourblind-safe signal colours (blue = eQTL "real", vermilion = pQTL "artifact")
BLUE = "#0072B2"
VERMILION = "#D55E00"
GWAS_GREY = "#8C8C8C"

ROOT = Path(__file__).resolve().parent.parent.parent
GWAS_F = ROOT / "03_Analysis/data/bbj_serping1_locus.tsv"
EQTL_F = ROOT / "03_Analysis/data/jctf2024_serping1_cis_eqtl.tsv"
PQTL_F = ROOT / "03_Analysis/data/coloc_serping1.tsv"
RDMAP = ROOT / "03_Analysis/data/roadmap"
OUT = "serping1_omics_locus_plot"

LO, HI = 57_200_000, 57_600_000   # hg19, ~400 kb centred on SERPING1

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
    """UCSC-style row packing: each row's genes are >= min_gap apart so their
    centered labels do not overlap."""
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

# Roadmap 15-state collapsed to 7 functional groups (colourblind-safe, no rainbow)
GROUPS = [
    ("Promoter",      "#D73027", ["1_TssA", "2_TssAFlnk"]),
    ("Transcription", "#4DAF4A", ["3_TxFlnk", "4_Tx", "5_TxWk"]),
    ("Enhancer",      "#FFB300", ["6_EnhG", "7_Enh"]),
    ("Bivalent",      "#984EA3", ["10_TssBiv", "11_BivFlnk", "12_EnhBiv"]),
    ("Repressed",     "#999999", ["13_ReprPC", "14_ReprPCWk"]),
    ("Het/ZNF",       "#56B4E9", ["8_ZNF/Rpts", "9_Het"]),
    ("Quiescent",     "#ECECEC", ["15_Quies"]),
]
STATE2GROUP = {s: gi for gi, (_, _, states) in enumerate(GROUPS) for s in states}

EPIGENOMES = [
    ("E003", "ESC"), ("E017", "iPSC"), ("E004", "ES-deriv"),
    ("E033", "Blood & T-cell"), ("E032", "HSC & B-cell"),
    ("E026", "Mesenchymal"), ("E096", "Epithelial"), ("E071", "Brain"),
    ("E107", "Muscle"), ("E095", "Heart"), ("E075", "Digestive"),
    ("E090", "Other"), ("E123", "ENCODE"),
]


def load_col(fn, pos_col, p_col, skip=1):
    out = []
    with open(fn, encoding="utf-8") as f:
        if skip:
            f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            try:
                pos = int(float(p[pos_col])); pv = float(p[p_col])
            except (ValueError, IndexError):
                continue
            if LO <= pos <= HI and pv > 0:
                out.append((pos, pv))
    return out


def load_eqtl():
    out = []
    with open(EQTL_F, encoding="utf-8") as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            pos = int(p[0].split(":")[1]); pv = float(p[9])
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


def main():
    gwas = load_col(GWAS_F, 0, 5)
    pqtl = load_col(PQTL_F, 1, 9)
    eqtl = load_eqtl()
    print(f"in window: GWAS {len(gwas)}, pQTL {len(pqtl)}, eQTL {len(eqtl)}")

    pqtl_lead = min(pqtl, key=lambda x: x[1])
    eqtl_lead = min(eqtl, key=lambda x: x[1])
    print(f"pQTL lead pos={pqtl_lead[0]}  -log10(P)={-np.log10(pqtl_lead[1]):.1f}")
    print(f"eQTL lead pos={eqtl_lead[0]}  -log10(P)={-np.log10(eqtl_lead[1]):.2f}")

    gx = [g[0] for g in gwas]; gy = -np.log10([g[1] for g in gwas])
    ex = [e[0] for e in eqtl]; ey = -np.log10([e[1] for e in eqtl])
    p_on = [q for q in pqtl if -np.log10(q[1]) < 55]
    px = [q[0] for q in p_on]; py = [-np.log10(q[1]) for q in p_on]

    NBIN = (HI - LO) // 200
    nrows = len(EPIGENOMES)
    chrom = np.zeros((nrows, NBIN), dtype=int)
    for i, (eid, _) in enumerate(EPIGENOMES):
        chrom[i] = load_chromatin(eid, NBIN)

    mm = 1 / 25.4
    n_gene_rows = len(GENE_ROWS)
    print(f"gene rows: {n_gene_rows}")
    fig = plt.figure(figsize=(174 * mm, 220 * mm))
    gs = fig.add_gridspec(5, 1, height_ratios=[1.8, 1.1, 1.1, 1.7, 0.25 * n_gene_rows],
                          hspace=0.10, left=0.14, right=0.97, top=0.95, bottom=0.13)
    ax1 = fig.add_subplot(gs[0]); ax2 = fig.add_subplot(gs[1], sharex=ax1)
    ax3 = fig.add_subplot(gs[2], sharex=ax1); ax4 = fig.add_subplot(gs[3], sharex=ax1)
    ax5 = fig.add_subplot(gs[4], sharex=ax1)

    # a: GWAS
    ax1.scatter(gx, gy, s=4, c=GWAS_GREY, linewidths=0, zorder=2)
    ax1.axhline(-np.log10(5e-8), ls="--", c="#555555", lw=1.1, zorder=1)
    ax1.text(HI, -np.log10(5e-8), r"$5\times10^{-8}$", va="top", ha="right",
             fontsize=6.5, color="#555555")
    ax1.axvline(pqtl_lead[0], ls="--", c=VERMILION, lw=1.4, zorder=1)
    ax1.axvline(eqtl_lead[0], ls="--", c=BLUE, lw=1.4, zorder=1)
    ax1.set_ylabel(r"CRC GWAS  $-\log_{10}(P)$")
    ax1.legend(handles=[
        Line2D([], [], ls="--", c=VERMILION, lw=1.4, label="pQTL lead (V480M block)"),
        Line2D([], [], ls="--", c=BLUE, lw=1.4, label="top cis-eQTL (rs11607122)"),
    ], loc="upper right", bbox_to_anchor=(1.0, 0.90), frameon=False, fontsize=7)
    ps.panel_label(ax1, "a")
    ax1.tick_params(labelbottom=False)

    # b: eQTL
    ax2.scatter(ex, ey, s=5, c=BLUE, marker="x", linewidths=0.7, zorder=2)
    ax2.scatter([eqtl_lead[0]], [-np.log10(eqtl_lead[1])], marker="*", s=140,
                facecolor=BLUE, edgecolor="#222222", lw=0.7, zorder=5)
    ax2.set_ylabel(r"$-\log_{10}(P)$ eQTL")
    ax2.set_ylim(0, 7.5)
    ax2.text(0.012, 0.90, "SERPING1 (whole-blood eQTL, JCTF)", transform=ax2.transAxes,
             fontsize=7, va="top")
    ps.panel_label(ax2, "b")
    ax2.tick_params(labelbottom=False)

    # c: pQTL (off-scale V480M block shown as a single top marker, not a flat pileup)
    ax3.scatter(px, py, s=5, c=VERMILION, linewidths=0, zorder=2)
    ax3.scatter([pqtl_lead[0]], [54], marker="D", s=70, facecolor=VERMILION,
                edgecolor="#222222", lw=0.7, zorder=5)
    ax3.text(0.985, 0.90, r"peak $-\log_{10}(P)$ = 283  (off-scale)",
             transform=ax3.transAxes, fontsize=6.5, ha="right", va="top",
             color=VERMILION)
    ax3.set_ylim(0, 60)
    ax3.set_ylabel(r"$-\log_{10}(P)$ pQTL")
    ax3.text(0.012, 0.90, "SERPING1 (plasma pQTL, CKB SomaScan)", transform=ax3.transAxes,
             fontsize=7, va="top")
    ps.panel_label(ax3, "c")
    ax3.tick_params(labelbottom=False)

    # d: chromatin state heatmap (7 functional groups)
    cmap = ListedColormap([g[1] for g in GROUPS])
    ax4.imshow(chrom, aspect="auto", interpolation="nearest", cmap=cmap,
               extent=[LO, HI, nrows, 0], vmin=0, vmax=len(GROUPS) - 1)
    ax4.set_yticks(np.arange(nrows) + 0.5)
    ax4.set_yticklabels([e[1] for e in EPIGENOMES], fontsize=6)
    ax4.set_ylabel("chromatin state", fontsize=7)
    ps.panel_label(ax4, "d")
    ax4.tick_params(labelbottom=False)

    # e: gene track (UCSC-style row packing, no label overlap)
    ystep = 0.18
    for ri, row in enumerate(GENE_ROWS):
        y = -ri * ystep
        for (s, e, name, strand) in row:
            mid = (s + e) / 2
            ax5.plot([s, e], [y, y], lw=2.5, color=ps.C["ink"], solid_capstyle="butt", zorder=2)
            hx = e if strand == 1 else s
            dx = 2500 if strand == 1 else -2500
            ax5.annotate("", xy=(hx + dx, y), xytext=(hx, y),
                         arrowprops=dict(arrowstyle="-|>", color=ps.C["ink"], lw=0.9), zorder=2)
            ax5.text(mid, y + 0.05, name, ha="center", va="bottom", fontsize=5)
    ax5.set_ylim(-(n_gene_rows - 1) * ystep - 0.10, 0.12)
    ax5.set_yticks([])
    ax5.spines["left"].set_visible(False)
    ps.panel_label(ax5, "e")
    ax5.set_xlim(LO, HI)
    ax5.set_xlabel("Chromosome 11 (Mb, hg19)")
    ax5.set_xticks(np.arange(57200000, 57600001, 100000))
    ax5.set_xticklabels([f"{x/1e6:.2f}" for x in np.arange(57200000, 57600001, 100000)])

    for ax in (ax1, ax2, ax3, ax4, ax5):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    leg = [Patch(facecolor=g[1], edgecolor="0.7", linewidth=0.5, label=g[0]) for g in GROUPS]
    ax4.legend(handles=leg, loc="upper right", ncol=2, fontsize=5.5, frameon=True,
               facecolor="white", edgecolor="0.7", borderpad=0.4, labelspacing=0.35,
               columnspacing=1.0, handlelength=1.2, handleheight=1.0)

    ps.save(fig, OUT)
    print("saved", OUT)


if __name__ == "__main__":
    main()
