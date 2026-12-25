#!/usr/bin/env python3
"""Figure: SERPING1 细胞区室定位在两个独立单细胞图谱中的复现。

为什么是这种形式（今日调研结论）：
 * 跨独立单细胞图谱的复现，文献里一律用**并排面板 / 分组柱**（Ku 2025 Fig1C,D 五套数据并排；
   Liu 2026 Fig6A-C 两个队列并排；Lee 2025 Fig3e 逐数据集柱），**0/15 用森林图**——
   森林图严格保留给带 95% CI 的效应量。故本图用分组柱，不做森林。
 * 两图谱总阳性率差 4.3 倍（5.66% vs 24.41%），是测序深度差异而非生物学。
   左面板给绝对阳性率并各画一条本图谱总水平参考线；
   **右面板给"区室 ÷ 本图谱肿瘤上皮"**——分子分母同源自消，深度自动抵消，
   也正是正文主张复现的那个量（15.6x vs 31x）。
   不用"除以本图谱总水平"：两图谱总水平本身不可比，会诱导"atlas1 富集 4 倍"的误读。
 * CD8+ T 只在 atlas 2 有，作为**特异性对照**单独标注，不假装两图谱都有。

数据全部现算：atlas1 从 gse178341_serping1_stratified.tsv 的 "MMRp vs MMRd" 斜杠对
合并出区室总体；atlas2 从 gse144735_serping1_positivity.tsv 的 mapped 行读取。
跑法（项目根目录）：py 03_Analysis/scripts/73_fig_atlas_replication.py
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from plot_style import C, panel_label, save

DATA = Path("03_Analysis/data")
ORDER = ["Fibro", "Macro", "Endo", "Epi"]
NAME = {"Fibro": "fibroblast", "Macro": "macrophage", "Endo": "endothelial", "Epi": "tumour epithelium"}


def atlas1():
    """stratified.tsv 的 'MMR within X' 行存的是 'MMRp vs MMRd' 斜杠对，需合并。
    注意：区室加总只覆盖有 MMR 注释的细胞（约 148,758），**不等于全图谱 370,115**，
    所以图谱级总阳性率必须另取，否则归一化分母会虚高（第一版就因此算成 10.01%）。"""
    agg = {}
    for r in csv.DictReader(open(DATA / "gse178341_serping1_stratified.tsv", encoding="utf8"), delimiter="\t"):
        s = r["stratum"]
        if s.startswith("MMR within"):
            comp = s.split("within ")[1]
            n = [int(x) for x in r["n_cells"].split("/")]
            p = [int(x) for x in r["n_pos"].split("/")]
            a = agg.setdefault(comp, [0, 0])
            a[0] += sum(n); a[1] += sum(p)
    # 图谱级总阳性率：SPECIMEN_TYPE 的 T + N 覆盖全部细胞
    tn = [0, 0]
    for r in csv.DictReader(open(DATA / "gse178341_serping1_contrasts.tsv", encoding="utf8"), delimiter="\t"):
        if r["stratum"] == "SPECIMEN_TYPE":
            tn[0] += int(r["n1"]) + int(r["n2"])
            tn[1] += int(r["pos1"]) + int(r["pos2"])
    return agg, tn


def atlas2():
    """mapped 行 = 归到四区室的子集；subtype 行 = 数据集自身注释的全量。
    总阳性率必须用 subtype 全量算（mapped 只是子集），否则归一化分母偏小。"""
    mapped, sub = {}, {}
    for r in csv.DictReader(open(DATA / "gse144735_serping1_positivity.tsv", encoding="utf8"), delimiter="\t"):
        if r["level"] == "mapped":
            mapped[r["key"]] = (int(r["n_cells"]), int(r["n_positive"]))
        elif r["level"] == "subtype":
            sub[r["key"]] = (int(r["n_cells"]), int(r["n_positive"]))
    return mapped, sub


def main():
    a1, t1 = atlas1()
    a2map, a2sub = atlas2()
    # atlas2 总体阳性率：由 69 号脚本打印过，这里从 subtype 全量重算更稳
    n_all = sum(v[0] for v in a2sub.values()); p_all = sum(v[1] for v in a2sub.values())
    # 分母自证：subtype 全量必须等于注释表的细胞总数（从原始注释现算，不写常量），
    # 否则说明有细胞未被注释覆盖，归一化基准就是错的
    ann = Path("02_Data/GEO/GSE144735/GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz")
    expect = None
    if ann.exists():
        import gzip
        expect = sum(1 for i, _ in enumerate(gzip.open(ann, "rt", errors="ignore")) if i > 0)
    if expect is not None:
        assert n_all == expect, f"subtype 全量 {n_all:,} != 注释表 {expect:,}，分母不可用"
    t2 = [n_all, p_all]
    pct1 = {c: 100 * a1[c][1] / a1[c][0] for c in ORDER}
    pct2 = {c: 100 * a2map[k][1] / a2map[k][0] for c, k in
            zip(ORDER, ["fibroblasts", "macrophages", "endothelium", "tumour epithelium"])}
    o1 = 100 * t1[1] / t1[0]
    o2 = 100 * p_all / n_all
    # atlas1 图谱级分母自证：应等于正文的 20,947/370,115 = 5.66%
    assert t1 == [370115, 20947], f"atlas1 全图谱分母异常 {t1}，应为 [370115, 20947]"
    assert abs(o1 - 5.66) < 0.02, f"atlas1 总阳性率 {o1:.2f}% 与正文 5.66% 不符"
    cd8 = None
    for k, v in a2sub.items():
        if k.endswith("CD8+ T cells"):
            cd8 = 100 * v[1] / v[0]

    fig = plt.figure(figsize=(6.9, 3.8))
    # ---------------- (a) 绝对阳性率 ----------------
    axa = fig.add_axes([0.085, 0.20, 0.39, 0.66])
    x = np.arange(len(ORDER)); w = 0.36
    axa.bar(x - w / 2, [pct1[c] for c in ORDER], w, color=C["risk"], alpha=.88,
            edgecolor="white", linewidth=0.4, label=f"GSE178341 (n = {t1[0]:,})")
    axa.bar(x + w / 2, [pct2[c] for c in ORDER], w, color=C["hl"], alpha=.92,
            edgecolor="white", linewidth=0.4, label=f"GSE144735 (n = {n_all:,})")
    axa.axhline(o1, color=C["risk"], ls=":", lw=1.05, zorder=2)
    axa.axhline(o2, color=C["hl"], ls="--", lw=1.05, zorder=2)
    for i, c in enumerate(ORDER):
        axa.text(i - w / 2, pct1[c] + 1.6, f"{pct1[c]:.1f}", ha="center", va="bottom", fontsize=6.8)
        axa.text(i + w / 2, pct2[c] + 1.6, f"{pct2[c]:.1f}", ha="center", va="bottom", fontsize=6.8)
    axa.set_xticks(x); axa.set_xticklabels([NAME[c] for c in ORDER], fontsize=7.2, rotation=18, ha="right")
    axa.set_ylabel("SERPING1-positive cells (%)", fontsize=8.0)
    axa.set_xlim(-0.55, 3.65)
    axa.set_ylim(0, 102)
    axa.set_title("Absolute positivity by compartment", fontsize=8.4, pad=9)
    axa.grid(axis="y", color=C["grid"], lw=.5); axa.set_axisbelow(True)
    axa.legend(fontsize=6.8, frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.94, loc="upper right")
    # 参考线标签放第 4 柱（tumour epithelium）上方宽敞空白区，用细指针指到虚线，彻底零压柱
    axa.annotate(f"atlas-2 overall {o2:.1f}%", xy=(3.18, o2), xytext=(3.55, 44.0),
                 fontsize=6.5, color=C["hl"], ha="right", va="center",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#ECD8BF", alpha=0.94),
                 arrowprops=dict(arrowstyle="-", color=C["hl"], lw=0.75))
    axa.annotate(f"atlas-1 overall {o1:.1f}%", xy=(3.18, o1), xytext=(3.55, 16.5),
                 fontsize=6.5, color=C["risk"], ha="right", va="center",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#F0CECE", alpha=0.94),
                 arrowprops=dict(arrowstyle="-", color=C["risk"], lw=0.75))
    panel_label(axa, "a", x=-0.18, y=1.14)

    # ---------------- (b) 深度归一化富集倍数 ----------------
    axb = fig.add_axes([0.565, 0.20, 0.41, 0.66])
    # 跨图谱可比的量 = 区室 ÷ 本图谱肿瘤上皮。分子分母同源自消，检出深度自动抵消；
    # 若改用"除以本图谱总水平"，两图谱总水平本身差 4.3 倍，会被误读成富集程度差 4 倍
    base1, base2 = pct1["Epi"], pct2["Epi"]
    r1 = [pct1[c] / base1 for c in ORDER]
    r2 = [pct2[c] / base2 for c in ORDER]
    axb.bar(x - w / 2, r1, w, color=C["risk"], alpha=.88, edgecolor="white", linewidth=0.4)
    axb.bar(x + w / 2, r2, w, color=C["hl"], alpha=.92, edgecolor="white", linewidth=0.4)
    for i in range(len(ORDER)):
        axb.text(i - w / 2, r1[i] + .55, f"{r1[i]:.1f}", ha="center", va="bottom", fontsize=6.8)
        axb.text(i + w / 2, r2[i] + .55, f"{r2[i]:.1f}", ha="center", va="bottom", fontsize=6.8)
    axb.set_xticks(x); axb.set_xticklabels([NAME[c] for c in ORDER], fontsize=7.2, rotation=18, ha="right")
    axb.set_ylabel("Fold over own atlas tumour epithelium", fontsize=8.0)
    axb.set_xlim(-0.55, 4.30)
    axb.set_ylim(0, max(max(r1), max(r2)) * 1.18)
    axb.set_title("Depth-normalized enrichment", fontsize=8.4, pad=9)
    axb.grid(axis="y", color=C["grid"], lw=.5); axb.set_axisbelow(True)
    if cd8 is not None:
        c2 = cd8 / base2
        axb.scatter([3.78], [c2], s=36, color=C["neutral"], edgecolors=C["ink"], lw=0.5, zorder=4, marker="D")
        axb.annotate(f"CD8$^+$ T\n(atlas 2)\n{c2:.2f}×", xy=(3.78, c2 + 0.5), xytext=(3.82, 7.2),
                     fontsize=6.4, color="#555555", ha="center", va="bottom",
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#D8DCE2", alpha=0.94),
                     arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.20", color=C["neutral"], lw=0.75))
    panel_label(axb, "b", x=-0.16, y=1.14)

    save(fig, "Fig15_atlas_replication", target_width_mm=178.0)
    print(f"atlas1 overall={o1:.2f}%  compartments=" +
          ", ".join(f"{NAME[c]} {pct1[c]:.2f}%" for c in ORDER))
    print(f"atlas2 overall={o2:.2f}%  compartments=" +
          ", ".join(f"{NAME[c]} {pct2[c]:.2f}%" for c in ORDER))
    print(f"CD8 T (atlas2)={cd8:.2f}%  -> 对肿瘤上皮 {cd8/base2:.2f}x（面板 b 同分母）")
    print(f"fold-over-epithelium  atlas1=" + ", ".join(f"{NAME[c]} {v:.1f}" for c, v in zip(ORDER, r1)))
    print(f"                      atlas2=" + ", ".join(f"{NAME[c]} {v:.1f}" for c, v in zip(ORDER, r2)))
    print("正文对照区间 GSE178341: fibro 73-82 / macro 33-41 / endo 32-34 / epi 2-3")


if __name__ == "__main__":
    main()
