#!/usr/bin/env python3
"""DRAFT — SERPING1 候选基因区域图 (LocusZoom 风格) + LD 热图 (r²)。

仿玉米 GWAS 三联图的「区域关联图 + LD 热图」两块，搬来画 SERPING1 单座位：
 * (a) 上：区域关联图 — CKB cis-pQTL（右轴，-log10P 到 ~283）+ BBJ CRC（左轴，~4）
       双轴避免 pQTL 把 CRC 压成贴底直线（同 72 号脚本教训）。底部画 SERPING1 基因模型。
 * (b) 下：LD 热图 — 1000G EAS 的 r²（coloc_ld_clean.bin 存的是 r，平方成 r²）。
       承重墙可视化：rs4926(V480M) ↔ rs34052104(lead) ↔ rs10896632(Olink) 完全连锁 r²=1.00。

GRCh37 坐标（已用 coloc 峰值 + haplotype_audit + multiv_repro 三处交叉核实）：
  rs28362951(eQTL)  57,372,526
  rs4926  (V480M)   57,381,989
  rs34052104(lead)  57,384,519   <- coloc p_pqtl 峰值实测 = 57384519 ✓
  rs10896632(Olink) 57,390,302

铁律：关联数字从 coloc_serping1.tsv 现算，LD 从 coloc_ld_clean.bin 现算。
      基因模型为 Ensembl GRCh37 真实注释（canonical ENST00000278407 = NM_000062，8 外显子）。
跑法（项目根目录）：py 03_Analysis/scripts/76_fig_locuszoom_draft.py
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from plot_style import C, panel_label, save

DATA = Path("03_Analysis/data")
LO, HI = 57.35e6, 57.43e6          # 60 kb 窗口：SERPING1 基因 + 完全连锁块
KEYS = [
    ("rs28362951", 57372526, "eQTL IV", C["protect"]),
    ("rs4926", 57381989, "V480M (missense)", C["risk"]),
    ("rs34052104", 57384519, "lead pQTL", C["hl"]),
    ("rs10896632", 57390302, "Olink IV", C["neutral"]),
]


def nl(p):
    try:
        return -math.log10(float(p))
    except (TypeError, ValueError):
        return None


def load_regional():
    pq, bc = [], []
    for r in csv.DictReader(open(DATA / "coloc_serping1.tsv", encoding="utf-8"), delimiter="\t"):
        pos = float(r["POS"])
        if LO <= pos <= HI:
            a, b = nl(r["p_pqtl"]), nl(r["p_crc"])
            if a is not None:
                pq.append((pos, a))
            if b is not None:
                bc.append((pos, b))
    return pq, bc


def load_ld():
    positions = np.array([int(x) for x in (DATA / "coloc_ld_clean_positions.txt").read_text().split()])
    n = len(positions)
    R = np.fromfile(DATA / "coloc_ld_clean.bin", dtype=np.float64).reshape(n, n)
    r2 = R ** 2                                  # .bin 存相关系数 r，LD 热图要 r²
    sel = (positions >= LO) & (positions <= HI)
    return positions[sel], r2[np.ix_(sel, sel)], n


def gene_track(ax):
    """SERPING1 基因模型 — Ensembl GRCh37 真实注释（canonical ENST00000278407 = NM_000062）。"""
    # GRCh37 8 外显子（grch37.rest.ensembl.org，canonical transcript，strand +）。
    # 转录本 57,364,991–57,382,326；坐标 Mb，与区域散点同单位。
    exons = [(57.364991, 57.365195), (57.365722, 57.365794), (57.367352, 57.367850),
             (57.369508, 57.369642), (57.373483, 57.373686), (57.373881, 57.374020),
             (57.379190, 57.379409), (57.381801, 57.382326)]
    gs, ge = 57.364991, 57.382326
    ax.axhline(0, color=C["ink"], lw=1.0)
    ax.plot([gs, ge], [0, 0], color=C["ink"], lw=2.5, solid_capstyle="butt")
    for i, (s, e) in enumerate(exons):
        ax.add_patch(Rectangle((s, -0.35), (e - s), 0.7,
                               facecolor=C["ink"], edgecolor="none"))
    ax.text((gs + ge) / 2, 1.05, "SERPING1", ha="center", va="bottom", fontsize=8,
            style="italic", color=C["ink"])
    # 标 V480M 所在外显子
    ax.annotate("V480M\n(rs4926)", xy=(57.381989, -0.45), xytext=(57.381989, -2.0),
                ha="center", fontsize=7, color=C["risk"],
                arrowprops=dict(arrowstyle="-", color=C["risk"], lw=0.7))
    ax.set_xlim(LO / 1e6, HI / 1e6)
    ax.set_ylim(-2.6, 1.6)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def main():
    pq, bc = load_regional()
    pos_ld, r2, n_tot = load_ld()
    print(f"regional: pQTL {len(pq)} pts (max -log10P={max(y for _, y in pq):.1f}), "
          f"CRC {len(bc)} pts (max -log10P={max(y for _, y in bc):.2f})")
    print(f"LD matrix: total {n_tot} variants; window {len(pos_ld)} variants "
          f"(offdiag max r2 = {np.max(r2 - np.eye(len(pos_ld))):.3f})")

    fig = plt.figure(figsize=(6.15, 7.0))

    # ---------------- (a) 区域关联图 ----------------
    axa = fig.add_axes([0.10, 0.47, 0.86, 0.36])
    axp = axa.twinx()
    xs, ys = zip(*bc)
    axa.plot([x / 1e6 for x in xs], ys, ".", ms=2.2, color=C["protect"], alpha=.55, lw=0,
             label="BBJ CRC (left)")
    axa.set_ylim(0, max(ys) + 1.2)
    axa.set_ylabel(r"$-\log_{10} P$  (CRC)", color=C["protect"])
    axa.tick_params(axis="y", colors=C["protect"], labelsize=8)
    xs, ys = zip(*pq)
    axp.plot([x / 1e6 for x in xs], ys, ".", ms=1.6, color=C["hl"], alpha=.7, lw=0,
             label="CKB cis-pQTL (right)")
    axp.set_ylim(0, max(ys) + 40)
    axp.set_ylabel(r"$-\log_{10} P$  (pQTL)", color=C["hl"])
    axp.tick_params(axis="y", colors=C["hl"], labelsize=8)
    axa.set_xlim(LO / 1e6, HI / 1e6)
    axa.grid(color=C["grid"], lw=.5)
    axa.set_axisbelow(True)
    for name, pos, label, col in KEYS:
        if name in ("rs34052104", "rs4926"):
            axp.scatter([pos / 1e6], [max(y for _, y in pq) * 0.90], s=34, marker="D",
                        facecolor="white", edgecolor=col, zorder=5, lw=1.2)
        else:
            axa.axvline(pos / 1e6, color=col, lw=.7, ls=":", alpha=.8)
    axp.text(57.3845, max(y for _, y in pq) * 0.74, "lead pQTL\n(rs34052104)",
             fontsize=7.5, color=C["hl"], ha="center", va="top")
    axa.text(57.3725, 1.2, "rs28362951\neQTL", fontsize=7, color=C["protect"], ha="center")
    axa.text(57.3905, 1.2, "rs10896632\nOlink", fontsize=7, color=C["neutral"], ha="center")
    h1, l1 = axa.get_legend_handles_labels()
    h2, l2 = axp.get_legend_handles_labels()
    axa.legend(h1 + h2, l1 + l2, fontsize=7.5, frameon=False, ncol=2, loc="upper left",
               handletextpad=.1, columnspacing=.8)
    panel_label(axa, "a")

    # 基因轨道（区域图底部）
    axg = fig.add_axes([0.10, 0.41, 0.86, 0.045], sharex=axa)
    gene_track(axg)
    axa.set_xlabel("")

    # ---------------- (b) LD 热图 (r²) ----------------
    axb = fig.add_axes([0.14, 0.06, 0.62, 0.28])
    m = len(pos_ld)
    # 上三角 + 对角线：只画下三角（LD 矩阵对称）
    mask = np.triu(np.ones((m, m), dtype=bool), k=1)
    shown = np.ma.masked_where(mask, r2)
    im = axb.imshow(shown, cmap="Reds", vmin=0, vmax=1, aspect="auto",
                    origin="upper", interpolation="nearest")
    axb.set_xlim(-0.5, m - 0.5)
    axb.set_ylim(m - 0.5, -0.5)
    # 坐标刻度：稀疏标几个物理位置
    step = max(1, m // 6)
    ticks = list(range(0, m, step))
    axb.set_xticks(ticks)
    axb.set_xticklabels([f"{pos_ld[i] / 1e6:.2f}" for i in ticks], fontsize=6.5, rotation=45)
    axb.set_yticks(ticks)
    axb.set_yticklabels([f"{pos_ld[i] / 1e6:.2f}" for i in ticks], fontsize=6.5)
    axb.set_xlabel("chr11 position (Mb, GRCh37)")
    axb.set_ylabel("chr11 position (Mb, GRCh37)")
    # 关键变异在对角线上标注
    for name, pos, label, col in KEYS:
        j = int(np.argmin(np.abs(pos_ld - pos)))
        if abs(pos_ld[j] - pos) > 2000:
            continue
        axb.plot(j, j, marker="o", ms=3, mfc="none", mec=col, mew=1.0)
    cbar = fig.colorbar(im, cax=fig.add_axes([0.79, 0.06, 0.02, 0.28]))
    cbar.set_label(r"$r^2$", fontsize=8)
    cbar.ax.tick_params(labelsize=7)
    panel_label(axb, "b")

    # 图例：关键变异
    leg = fig.add_axes([0.83, 0.06, 0.16, 0.28])
    leg.axis("off")
    leg.set_xlim(0, 1)
    leg.set_ylim(0, 1)
    for i, (name, pos, label, col) in enumerate(KEYS):
        y = 1 - (i + 0.5) / len(KEYS)
        leg.plot([0.03], [y], "D", mfc="white", mec=col, mew=1.2, ms=6)
        leg.text(0.14, y, f"{name}\n{label}", fontsize=7, va="center", color=C["ink"])

    save(fig, "FigDraft_locuszoom_serping1")
    print("saved draft -> 03_Analysis/figures/FigDraft_locuszoom_serping1.{pdf,png}")


if __name__ == "__main__":
    main()
