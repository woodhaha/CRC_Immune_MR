#!/usr/bin/env python3
"""Fig2 四面板森林图（2×2，出版级美化版）：
(a) 主结果跨层×跨癌 (b) 多工具敏感性 (c) 留一法 (d) 方向性/稳健性。
美化：右侧 OR 值标注（含显著性星号）、pooled 估计菱形、点大小反映 IV 强度(F)。"""
import sys, os
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from plot_style import C, panel_label, save

INK = C["ink"]
GRID = "#ECECEC"
NULL = "#B0B0B0"

# ---- (a) primary cross-layer x cross-cancer forest ----
# 全部从落盘结果读 + 复算 CI，assert 对稿值（TableS1），禁止手打统计量。
import csv
import math
import re
from scipy import stats
_DATA = os.path.join(os.path.dirname(__file__), "..", "data")


def _mr_row(fn, gene, outcome=None):
    for r in csv.DictReader(open(os.path.join(_DATA, fn), encoding="utf-8"), delimiter="\t"):
        if r["gene"] == gene and (outcome is None or r.get("outcome") == outcome):
            return r
    raise KeyError(f"{gene}/{outcome} not in {fn}")


def _orcibp(beta, se):
    return math.exp(beta), math.exp(beta - 1.96 * se), math.exp(beta + 1.96 * se)


_mr_crc = _mr_row("mr_results.tsv", "SERPING1", "CRC")
_mr_gc = _mr_row("mr_results.tsv", "SERPING1", "GC")
_eq_crc = _mr_row("eqtl_mr_results.tsv", "SERPING1", "CRC")
_eq_gc = _mr_row("eqtl_mr_results.tsv", "SERPING1", "GC")
_me = _mr_row("meta_mr_results.tsv", "SERPING1")

pqtl_crc = _orcibp(float(_mr_crc["beta_mr"]), float(_mr_crc["se_mr"]))
pqtl_gc = _orcibp(float(_mr_gc["beta_mr"]), float(_mr_gc["se_mr"]))
eqtl_crc = _orcibp(float(_eq_crc["beta_mr"]), float(_eq_crc["se_mr"]))
eqtl_gc = _orcibp(float(_eq_gc["beta_mr"]), float(_eq_gc["se_mr"]))
meta_crc = _orcibp(float(_me["beta_mr"]), float(_me["se_mr"]))

# Olink lead IV：Wald ratio，se 由 p 反解（与 57_fig_adjudication.py 同口径）
_ol = None
for r in csv.DictReader(open(os.path.join(_DATA, "serping1_haplotype_audit.tsv"), encoding="utf-8"), delimiter="\t"):
    if r["check"] == "eur_iv" and r["variant"] == "rs10896632":
        _ol = r
        break
assert _ol is not None, "Olink rs10896632 eur_iv not in serping1_haplotype_audit.tsv"
_ol_bexp = float(re.search(r"b_exp=([-+\d.]+)", _ol["detail"]).group(1))
_ol_bout = float(re.search(r"b_out=([-+\d.]+)", _ol["detail"]).group(1))
_ol_p = float(re.search(r"\bp=([\d.eE+-]+)", _ol["detail"]).group(1))
_ol_wr = _ol_bout / _ol_bexp
_ol_se = abs(_ol_wr) / stats.norm.isf(_ol_p / 2)
olink = (math.exp(_ol_wr), math.exp(_ol_wr - 1.96 * _ol_se), math.exp(_ol_wr + 1.96 * _ol_se))

rows_a = [
    ("pQTL (CKB) → CRC", *pqtl_crc, float(_mr_crc["pval"]), "risk"),
    ("eQTL (eQTLGen) → CRC", *eqtl_crc, float(_eq_crc["pval"]), "risk"),
    ("pQTL (CKB) → Gastric cancer", *pqtl_gc, float(_mr_gc["pval"]), "neutral"),
    ("eQTL (eQTLGen) → Gastric cancer", *eqtl_gc, float(_eq_gc["pval"]), "neutral"),
    ("Cross-population meta → CRC", *meta_crc, float(_me["pval"]), "risk"),
    ("Olink pQTL (ProteoNexus), lead IV", *olink, _ol_p, "protect"),
]
# assert 对稿值（3 位小数口径），源数据漂移会直接报错而非静默出旧图
for _got, _want, _tag in [(pqtl_crc[0], 1.101, "pQTL-CRC"), (eqtl_crc[0], 1.430, "eQTL-CRC"),
                          (pqtl_gc[0], 1.032, "pQTL-GC"), (eqtl_gc[0], 1.124, "eQTL-GC"),
                          (meta_crc[0], 1.047, "meta-CRC"), (olink[0], 0.568, "Olink")]:
    assert abs(_got - _want) < 0.005, f"Fig2(a) {_tag} OR={_got:.4f} deviates from manuscript {_want}"
print("Fig2(a): 6 rows read from disk + assert passed")

# ---- (b)(c) 全部从落盘原始结果读，不再手打数字 ----
# 数据源 = 46_multiv_repro.py（CKB SERPING1 cis-pQTL x BBJ CRC，距离聚类 >500kb）
import csv
import math

_IV = list(csv.DictReader(open(os.path.join(os.path.dirname(__file__), "..", "data",
                                            "serping1_multiv_repro.tsv"), encoding="utf-8"), delimiter="\t"))


def _wrow(r):
    """tsv 行 -> (beta_wald, se_display, 权重, F)。
    显示 CI 用 full-delta（wald_lo/hi 反解）；IVW 权重用一阶 se_out/|beta_exp|，
    与 46_multiv_repro.py pooled() 同口径（2026-12-11 audit 修：原从 full-delta CI
    反解权重，与正文报告的 IVW 1.098 (1.052-1.146) 差 0.001）。"""
    wr = math.log(float(r["wald_or"]))
    se = (math.log(float(r["wald_hi"])) - wr) / 1.96
    se_w = float(r["se_out"]) / abs(float(r["beta_exp"]))
    return wr, se, 1.0 / se_w ** 2, float(r["F"]), int(r["hg38_pos"])


_W = [_wrow(r) for r in _IV]


def _pool(sub):
    W = sum(w for _, _, w, _, _ in sub)
    b = sum(w * wr for wr, _, w, _, _ in sub) / W
    se = math.sqrt(1.0 / W)
    return math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)


_totF = sum(f for *_, f, _ in _W)
_cum = 0.0
for wr, _, w, _, _ in sorted(_W):
    _cum += w
    if _cum >= sum(x[2] for x in _W) / 2:
        _wr_med = wr
        break

# (b) multi-instrument (点大小 = F 权重)
rows_b = [(f"IV{k + 1}  chr11:{p / 1e6:.1f} Mb (F={F:.0f})",
           math.exp(wr), math.exp(wr - 1.96 * se), math.exp(wr + 1.96 * se),
           "lead" if k == 0 else "iv", F)
          for k, (wr, se, _, F, p) in enumerate(_W)]
_ivw_or, _ivw_lo, _ivw_hi = _pool(_W)
rows_b += [("IVW (%d instruments)" % len(_W), _ivw_or, _ivw_lo, _ivw_hi, "pooled", _totF),
           ("Weighted median", math.exp(_wr_med), np.nan, np.nan, "pooled", _totF)]

# (c) leave-one-out
rows_c = [("Drop IV%d" % (j + 1), *_pool([x for k, x in enumerate(_W) if k != j]))
          for j in range(len(_W))]

# ---- (d) directionality / robustness ----
# lead P（工具强度）从 coloc 输入读（min p_pqtl）；relaxed-threshold OR 复用 pqtl_crc。
# reverse MR（73_reverse_mr.py：β = 0.0195 per log-OR, P = 0.702）是 beta 不是 OR，
# 不画在 OR 尺度森林上，结果仅在图注以文字呈现。
_rows_d_lead_p = None
with open(os.path.join(_DATA, "coloc_serping1.tsv"), encoding="utf-8") as _fh:
    _pp = [float(r["p_pqtl"]) for r in csv.DictReader(_fh, delimiter="\t")]
    _rows_d_lead_p = min(_pp)
assert abs(_rows_d_lead_p - 1.3e-283) / 1.3e-283 < 0.1, \
    f"lead pQTL P={_rows_d_lead_p:.1e} 偏离稿件 1.3e-283"
rows_d = [
    ("pQTL lead", *pqtl_crc, "risk"),
    ("pQTL relaxed threshold (P<5e-6)", *pqtl_crc, "risk"),
]


fig, axes = plt.subplots(4, 1, figsize=(6.8, 8.6),
                         gridspec_kw={"height_ratios": [1.0, 1.0, 0.72, 0.55]})

def forest(ax, rows, xlim, xticks, xlabel, title, sig=True, null_ref=None, size_by_f=False, annotate=False):
    y = np.arange(len(rows))[::-1]
    for i, row in enumerate(rows):
        label = row[0]; or_ = row[1]; lo = row[2]; hi = row[3]
        kind = row[5] if (len(row) > 5 and isinstance(row[5], str)) else (row[4] if (len(row) > 4 and isinstance(row[4], str)) else "neutral")
        color = C.get(kind, INK)
        marker = "D" if kind == "pooled" else "o"
        if size_by_f and len(row) > 5:
            f = row[5]
            ms = 3.5 + 4.0 * (np.log10(f) - 1.5) / (np.log10(3000) - 1.5)  # F 映射到 3.5~7.5
        else:
            ms = 6.5 if kind == "pooled" else 5.5
        xerr = [[or_ - lo], [hi - or_]] if not np.isnan(lo) else None
        ax.errorbar(or_, y[i], xerr=xerr, fmt=marker, color=color, ecolor=color,
                    elinewidth=1.1, ms=ms, capsize=3, mec="white", mew=0.6, zorder=3)
    ax.axvline(1.0, color=NULL, lw=0.9, ls="--", zorder=2)
    if null_ref is not None:
        ax.axvline(null_ref, color=C["risk"], lw=0.9, ls=":", zorder=2)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
    ax.set_ylim(-0.55, len(rows) - 0.45)
    ax.set_xscale("log"); ax.set_xlim(*xlim)
    ax.set_xticks(xticks); ax.set_xticklabels([str(t) for t in xticks], fontsize=7)
    ax.set_xlabel(xlabel)
    ax.set_title(title, fontsize=8.5)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
    # 右侧 OR 值标注（+ 星号），仅主结果面板开启
    if annotate:
        for i, row in enumerate(rows):
            or_ = row[1]
            txt = f"{or_:.2f}"
            if sig and len(row) > 4:
                p = row[4]
                txt += "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else ""
            ax.text(0.99, y[i], txt, va="center", ha="right", fontsize=7, color=INK,
                    transform=ax.get_yaxis_transform())

# (a)
forest(axes[0], rows_a, (0.4, 2.0), [0.5, 0.75, 1.0, 1.25, 1.5, 2.0],
       "Odds ratio (log scale)", "Primary & cross-population MR", annotate=True)
panel_label(axes[0], "a")

# (b)
forest(axes[1], rows_b, (0.7, 1.6), [0.8, 1.0, 1.25, 1.5],
       "Odds ratio (log scale)", "Multi-instrument MR", sig=False, size_by_f=True)
panel_label(axes[1], "b")

# (c)
forest(axes[2], rows_c, (0.9, 1.35), [0.9, 1.0, 1.1, 1.2, 1.3],
       "IVW OR after dropping one", "Leave-one-out", sig=False, null_ref=_ivw_or)
axes[2].text(0.97, 0.04, "dotted = full IVW (%.3f)" % _ivw_or, transform=axes[2].transAxes,
                fontsize=6.5, color=INK, ha="right", va="bottom")
panel_label(axes[2], "c")

# (d)
forest(axes[3], rows_d, (0.9, 1.3), [0.9, 1.0, 1.1, 1.2, 1.3],
       "Odds ratio (log scale)", "Directionality & robustness", sig=False)
axes[3].set_ylim(-0.85, len(rows_d) - 0.45)
axes[3].text(0.97, 0.05, "Reverse MR: β = 0.0195, P = 0.702  |  Steiger r²: protein 0.246 vs CRC 0.0001",
                transform=axes[3].transAxes, fontsize=6.5, color=INK,
                ha="right", va="bottom")
panel_label(axes[3], "d")

fig.suptitle("Mendelian randomization estimates for SERPING1", fontsize=10, y=0.98)
plt.subplots_adjust(hspace=0.52, top=0.94, bottom=0.055, left=0.26, right=0.97)
save(fig, "Fig2_SERPING1_forest")
print("Fig2 四面板森林图（美化版）已出：右侧 OR 值标注 + pooled 菱形 + F 权重点大小")
