"""Unified publication style for all CRC_Immune_MR figures.

Single source of truth for palette, typography, panel labels, and export.
Nature/Int-J-Cancer conventions: muted colorblind-safe palette, Arial,
bold lowercase panel labels, only left+bottom spines, 300 dpi + vector PDF.
"""
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# ---- typography ------------------------------------------------------------
def _setup_fonts():
    # Prefer Arial / Helvetica (vector-safe, journal default); fall back gracefully.
    _fam = "DejaVu Sans"
    for fam in ("Arial", "Helvetica", "DejaVu Sans"):
        if any(fam.lower() in f.name.lower() for f in font_manager.fontManager.ttflist):
            _fam = fam
            plt.rcParams["font.family"] = fam
            break
    # mathtext must share the family so $...$ superscripts (10⁻⁴) render without
    # Unicode-glyph boxes and without a mid-annotation font switch.
    plt.rcParams["mathtext.fontset"] = "custom"
    plt.rcParams["mathtext.rm"] = _fam
    plt.rcParams["mathtext.it"] = _fam + ":italic"
    plt.rcParams["mathtext.bf"] = _fam
    plt.rcParams["font.size"] = 8
    plt.rcParams["axes.titlesize"] = 9
    plt.rcParams["axes.labelsize"] = 9
    plt.rcParams["xtick.labelsize"] = 8
    plt.rcParams["ytick.labelsize"] = 8
    plt.rcParams["legend.fontsize"] = 8
    plt.rcParams["axes.titleweight"] = "bold"

_setup_fonts()

# ---- geometry --------------------------------------------------------------
plt.rcParams["axes.linewidth"] = 0.6
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False
plt.rcParams["xtick.major.width"] = 0.6
plt.rcParams["ytick.major.width"] = 0.6
plt.rcParams["xtick.major.size"] = 2.5
plt.rcParams["ytick.major.size"] = 2.5
plt.rcParams["axes.edgecolor"] = "#333333"
plt.rcParams["xtick.color"] = "#333333"
plt.rcParams["ytick.color"] = "#333333"
plt.rcParams["pdf.fonttype"] = 42  # editable text in PDF

# ---- color palette (colorblind-safe, muted) --------------------------------
C = {
    "risk":     "#D73027",  # SERPING1-high / MSI-H / risk allele
    "protect":  "#4575B4",  # low / MSS / protective
    "neutral":  "#9E9E9E",
    "hl":       "#E08214",  # highlight (key-finding emphasis, distinct from risk red)
    "ink":      "#333333",
    "grid":     "#E0E0E0",
    # categorical (Brewer qualitative, used for cell types / gene categories)
    "cat": ["#D73027", "#4575B4", "#E08214", "#8073AC",
            "#35978F", "#C51B7D", "#7FBC41", "#FDB863"],
}

# ---- helpers ---------------------------------------------------------------
def panel_label(ax, text, x=-0.14, y=1.08, size=11):
    """Bold lowercase panel tag (a, b, c ...) top-left, journal convention."""
    ax.text(x, y, text, transform=ax.transAxes, fontsize=size,
            fontweight="bold", va="top", ha="left", color=C["ink"])

def despine(ax, left=True, bottom=True):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if not left:
        ax.spines["left"].set_visible(False)
    if not bottom:
        ax.spines["bottom"].set_visible(False)

def fmt_p(p):
    """Journal-style P value: 'P = 0.019' for P >= 0.01, else
    'P = 1.58 × 10⁻⁴' (mathtext superscript — no Unicode glyph dependency)."""
    if p >= 0.01:
        return f"$P = {p:.3f}$"
    e = int(math.floor(math.log10(p)))
    m = p / 10.0 ** e
    return f"$P = {m:.3g} \\times 10^{{{e}}}$"


def save(fig, name, dpi=300, target_width_mm=174.0):
    """Export both vector PDF and 300-dpi PNG into figures/.

    Resizes the figure to the journal's 174 mm column width before rendering so
    that lettering keeps its absolute pt size (>=8pt) at print size; bbox_inches
    ="tight" then crops residual whitespace. Without this, figures rendered at an
    oversized figsize would have 8pt lettering shrunk to ~4-6pt once placed.
    """
    out = "03_Analysis/figures/" + name
    w_in, h_in = fig.get_size_inches()
    tw_in = target_width_mm / 25.4
    if w_in > tw_in:
        fig.set_size_inches(tw_in, h_in * tw_in / w_in)
    fig.savefig(out + ".pdf", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(out + ".png", bbox_inches="tight", pad_inches=0.02, dpi=dpi)
    print("saved", out + ".{pdf,png}")
    plt.close(fig)
