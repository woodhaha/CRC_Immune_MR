#!/usr/bin/env python3
"""Figure: locus-level evidence for SERPING1 — 三联区域曲线 + 位点对撞 + 经验零分布 ECDF。

三块的作用（为什么不是再一张森林图）：
 * (a) 两条 CRC 曲线共用左轴（同量纲，正是要对比的对象），CKB pQTL 独占右轴。
     pQTL 的 -log10P 达 283，与 CRC 的 4 共轴会把 CRC 压成贴底直线（第一版踩过）。
     GCST009869 只覆盖 57.35-57.85 Mb，故用色带显式标注覆盖范围，避免"没有点"被读成"没有信号"。
 * (b) 每行一个位点，空心=BBJ、实心=更大的东亚-only 数据集。
     配色按**位点类别**（SERPING1=关键发现用 hl 橙，金标准=中性灰），
     不用 risk/protect —— 那两种颜色在本稿 palette 里专指风险/保护方向，
     借来表达"复制后变强/变弱"会造成语义误读（本项目 Fig9 红色改橙是同一教训）。
     方向由实心点落在哪一侧 + 箭头表达。
 * (c) 同染色体连续窗口的 min-p 经验 CDF。Lu 的 p 分布本身膨胀（lambda=1.18），
     均匀分布不能当基线，故给出经验零分布 + k 个独立均匀 p 的 min 理论曲线作参照。

铁律：所有数字从 data/*.tsv 现算，不写常量。
前置：先跑 68 / 70 号脚本导出 positive_control_loci.tsv 与 bbj_window_null.tsv。
跑法（项目根目录）：py 03_Analysis/scripts/72_fig_locus_evidence.py
"""
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from plot_style import C, panel_label, save

DATA = Path("03_Analysis/data")
NSIG = -math.log10(5e-8)
# GCST009869 窗口按 GRCh38 57.35-57.85Mb 过滤（65_/67_ 同口径）；panel a 的 coloc/BBJ
# 轨迹是 hg19，故 span 边界 liftover 到 hg19 显示（2026-12-11 audit：Lu 落盘已转真 hg19）。
import gzip as _gzip
try:
    from pyliftover import LiftOver
    _lo19 = LiftOver(str(Path("02_Data/GWAS/hg38ToHg19.over.chain.gz")))
    def _lift_mb(pos38):
        r = _lo19.convert_coordinate("chr11", pos38)
        return r[0][1] / 1e6 if r else None
except ImportError:
    def _lift_mb(pos38, chain_path=Path("02_Data/GWAS/hg38ToHg19.over.chain.gz")):
        best = None
        with _gzip.open(chain_path, "rt") as fh:
            active = False
            score = t_pos = q_pos = q_size = 0
            q_strand = "+"
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                if s.startswith("chain "):
                    p = s.split()
                    active = (p[2] == "chr11" and p[7] == "chr11" and int(p[5]) <= pos38 < int(p[6]))
                    if active:
                        score, t_pos = int(p[1]), int(p[5])
                        q_size, q_strand, q_pos = int(p[8]), p[9], int(p[10])
                elif active:
                    parts = [int(x) for x in s.split()]
                    size = parts[0]
                    if t_pos <= pos38 < t_pos + size:
                        offset = pos38 - t_pos
                        q_coord = (q_pos + offset) if q_strand == "+" else (q_size - 1 - (q_pos + offset))
                        if best is None or score > best[0]:
                            best = (score, q_coord)
                        active = False
                    elif len(parts) == 3:
                        t_pos += size + parts[1]
                        q_pos += size + parts[2]
                    else:
                        active = False
        return best[1] / 1e6 if best else None
LU_LO, LU_HI = _lift_mb(57_350_000), _lift_mb(57_850_000)


def nl(p):
    return -math.log10(float(p)) if p not in (None, "", "NA") else None


def load_regions():
    pq, bc = [], []
    with open(DATA / "coloc_serping1.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pos = float(r["POS"])
            if 56.8e6 < pos < 57.9e6:
                pq.append((pos, nl(r["p_pqtl"])))
                bc.append((pos, nl(r["p_crc"])))
    lu = []
    with open(DATA / "gcst009869_serping1_locus.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lu.append((float(r["pos_grch37"]), nl(r["p_value"])))
    return pq, bc, sorted(lu)


def load_rows():
    cmp_rows = list(csv.DictReader(open(DATA / "gcst009869_bbj_locus_compare.tsv", encoding="utf-8"), delimiter="\t"))
    pos_rows = list(csv.DictReader(open(DATA / "positive_control_loci.tsv", encoding="utf-8"), delimiter="\t"))
    return cmp_rows, pos_rows


def load_null():
    vals = [nl(r["min_p"]) for r in csv.DictReader(open(DATA / "bbj_window_null.tsv", encoding="utf-8"), delimiter="\t")]
    vals = [v for v in vals if v is not None]
    summ = next(csv.DictReader(open(DATA / "bbj_matched_window_corrected.tsv", encoding="utf-8"), delimiter="\t"))
    return vals, summ


def main():
    pq, bc, lu = load_regions()
    cmp_rows, pos_rows = load_rows()
    null_vals, null_summ = load_null()
    if not null_vals:
        raise SystemExit("缺 bbj_window_null.tsv —— 先跑 70 号脚本")

    fig = plt.figure(figsize=(6.85, 6.2))     # ~174 mm 画布；留足余量

    # ---------------- (a) ----------------
    axa = fig.add_axes([0.095, 0.565, 0.815, 0.315])
    axp = axa.twinx()
    axa.axvspan(LU_LO, LU_HI, color="#E9EDF2", alpha=.75, lw=0, zorder=0)
    xs, ys = zip(*[(x, y) for x, y in bc if y is not None])
    axa.plot([x / 1e6 for x in xs], ys, ".", ms=2.4, color=C["risk"], alpha=.65, lw=0,
             label="BBJ CRC (8,305 cases)")
    xs, ys = zip(*[(x, y) for x, y in lu if y is not None])
    axa.plot([x / 1e6 for x in xs], ys, ".", ms=2.6, color=C["protect"], alpha=.85, lw=0,
             label="East Asian-only CRC, GCST009869 (23,572 cases)")
    xs, ys = zip(*[(x, y) for x, y in pq if y is not None])
    axp.plot([x / 1e6 for x in xs], ys, ".", ms=1.8, color=C["hl"], alpha=.62, lw=0,
             label="CKB cis-pQTL (right axis)")
    crcmax = max(max(y for _, y in bc if y), max(y for _, y in lu if y))
    axa.set_ylim(0, crcmax + 2.2)
    axa.set_xlim(56.8, 57.9)
    axa.set_xlabel("chr11 position (Mb, GRCh37)", fontsize=8.0)
    axa.set_ylabel(r"$-\log_{10} P$  (CRC GWAS)", fontsize=8.0)
    axa.tick_params(labelsize=7.4)
    axp.set_ylim(0, max(y for _, y in pq if y) + 62)
    axp.set_ylabel(r"$-\log_{10} P$  (pQTL)", color=C["hl"], fontsize=8.0)
    axp.tick_params(axis="y", colors=C["hl"], labelsize=7.2)
    axp.spines["right"].set_visible(True)
    axp.spines["right"].set_color(C["hl"])
    axa.grid(color=C["grid"], lw=.5)
    axa.set_axisbelow(True)
    axa.annotate("GCST009869 covers this window only", xy=((LU_LO + LU_HI) / 2, .945),
                 xycoords=("data", "axes fraction"), ha="center", va="center",
                 fontsize=6.4, color=C["ink"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#CFD6DE", alpha=0.94),
                 zorder=5)
    hs1, ls1 = axa.get_legend_handles_labels()
    hs2, ls2 = axp.get_legend_handles_labels()
    axa.legend(hs1 + hs2, ls1 + ls2, fontsize=6.4, frameon=False, ncol=3, loc="upper center",
               handletextpad=.20, columnspacing=1.0, markerscale=2.2, bbox_to_anchor=(.5, 1.135))
    axa.set_title("Regional signals across chr11 SERPING1 cis locus", fontsize=8.5, pad=20)
    panel_label(axa, "a", x=-0.10, y=1.22)

    # ---------------- (b) ----------------
    axb = fig.add_axes([0.135, 0.080, 0.340, 0.375])
    pts = []
    SERP_IDS = {"rs34052104", "rs4926", "rs28362951", "rs10896632"}
    for r in pos_rows:
        # 必须把 SERPING1 自己的位点全部排除，否则它们会以灰色"金标准"身份出现在
        # 对照组里（上一版只滤了 rs34052104，rs4926 漏网，把自己的关键位点标成中性对照）
        if r["rsid"] in SERP_IDS:
            continue
        pb, pl = nl(r["p_bbj"]), nl(r["p_lu"])
        if pb is None or pl is None:
            continue
        pts.append((r["locus"].split()[0], pb, pl, False))
    for r in cmp_rows:
        if r["rsid"] not in ("rs34052104", "rs4926"):
            continue
        pts.append((f"SERPING1 {r['rsid'][2:]}", nl(r["p_bbj"]), nl(r["p_lu"]), True))
    pts.sort(key=lambda t: (not t[3], t[1]), reverse=False)
    for i, (name, a, b, is_key) in enumerate(pts):
        if is_key:
            axb.axhspan(i - 0.45, i + 0.45, color="#FDF6EC", lw=0, zorder=0)
        elif i % 2 == 0:
            axb.axhspan(i - 0.45, i + 0.45, color="#F7F8FA", lw=0, zorder=0)
        col = C["hl"] if is_key else C["neutral"]
        axb.plot([a, b], [i, i], "-", color=col, lw=2.0, zorder=1, alpha=.92)
        dx = 0.22 if b > a else -0.22
        axb.annotate("", xy=(b + dx, i), xytext=(b, i),
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=1.15, shrinkA=0, shrinkB=0))
        axb.scatter([a], [i], s=26, facecolor="white", edgecolor=C["ink"], zorder=3, lw=.75)
        axb.scatter([b], [i], s=30, color=col, zorder=3, edgecolor="none")
    axb.axvline(NSIG, color=C["ink"], ls=":", lw=.9)
    axb.set_yticks(range(len(pts)))
    axb.set_yticklabels([p[0] for p in pts], fontsize=6.6)
    axb.tick_params(axis="y", length=0)
    axb.tick_params(axis="x", labelsize=7.2)
    axb.set_xlabel(r"$-\log_{10} P$:  open = BBJ  $\rightarrow$  filled = larger EAS-only", fontsize=7.0)
    axb.set_ylim(-0.7, len(pts) - 0.25)
    axb.grid(axis="x", color=C["grid"], lw=.5)
    axb.set_axisbelow(True)
    axb.legend([plt.Line2D([], [], color=C["hl"], lw=2.4), plt.Line2D([], [], color=C["neutral"], lw=2.4)],
               ["SERPING1 haplotype", "canonical CRC loci"], fontsize=6.3, frameon=True,
               facecolor="white", edgecolor="#E2E5EA", framealpha=0.92,
               loc="lower right", handlelength=1.4)
    axb.set_title("SERPING1 vs canonical CRC loci", fontsize=8.3, pad=8)
    panel_label(axb, "b", x=-0.28, y=1.11)

    # ---------------- (c) ----------------
    axc = fig.add_axes([0.575, 0.080, 0.385, 0.375])
    v = sorted(null_vals)
    n = len(v)
    qs = [(i + 1) / (n + 1) for i in range(n)]
    axc.plot(v, qs, color=C["ink"], lw=1.6, label=f"Empirical null\n(n = {n:,} windows)")
    K = int(float(null_summ["k_window"]))
    th = sorted(-math.log10(max(1 - (1 - q) ** (1.0 / K), 1e-300)) for q in qs)
    axc.plot(th, qs, ls="--", lw=1.1, color=C["neutral"], label=f"k = {K:,} uniform-p\nmin reference")
    obs_bbj = nl(null_summ["min_p"])
    pct = float(null_summ["empirical_percentile"])
    axc.axvline(obs_bbj, color=C["hl"], lw=1.45, zorder=2)
    axc.annotate(f"BBJ SERPING1 region\n{obs_bbj:.2f} (top {pct*100:.1f}% of windows)",
                 xy=(obs_bbj, .44), xytext=(obs_bbj + .55, .40), fontsize=6.2, color=C["hl"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#ECD8BF", alpha=.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22", color=C["hl"], lw=.8),
                 zorder=4)
    # Lu 的区域 min p 与窗口变体数都从它自己的 tsv 现算，不写常量
    # 2026-12-11 audit 修：区域最小 P = max(-log10P)；原误取 min(-log10P)（=最大 P），
    # 值落在 xlim 外导致竖线+注释被整体裁剪、图中静默缺失。
    lu_k = len(lu)
    obs_lu = max((y for _, y in lu if y is not None), default=None)
    lu_ref = -math.log10(max(1 - 0.5 ** (1.0 / lu_k), 1e-300))   # k 个独立均匀 p 的 min 中位数
    # Lu 自己的匹配窗口经验零分布中位数（与 Discussion/STROBE 同基准，2026-12-11 audit 对齐）
    lu_row = next(r for r in csv.DictReader(open(DATA / "gcst009869_bbj_matched_window.tsv",
                  encoding="utf-8"), delimiter="\t") if r["dataset"] == "Lu")
    # 2026-12-11 R1：抽样块零分布（6.74e-5）构造无效，改用 83_ 连续窗口零分布
    lu_null = {r["metric"]: r["value"] for r in csv.DictReader(open(DATA / "gcst009869_contiguous_window_null.tsv",
               encoding="utf-8"), delimiter="\t")}
    lu_emp = nl(lu_null["null_median_min_p"])
    lu_pct = float(lu_null["empirical_percentile"]) * 100
    assert obs_lu is not None and abs(obs_lu - nl(lu_row["min_p"])) < 0.005, \
        f"Lu region min {obs_lu} 与存档 {lu_row['min_p']} 不符"
    assert lu_k == int(lu_row["k_window"]), f"Lu window k {lu_k} != {lu_row['k_window']}"
    axc.axvline(obs_lu, color=C["protect"], lw=1.45, ls="-.", zorder=2)
    axc.annotate(f"EAS-only SERPING1 region\n{obs_lu:.2f} (k = {lu_k:,})\nbelow empirical-null\nmedian {lu_emp:.2f} ({lu_pct:.0f}th pct;\nuniform {lu_ref:.2f})",
                 xy=(obs_lu, .79), xytext=(4.85, .64), fontsize=6.1, color=C["protect"],
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#C8D9EA", alpha=.94),
                 arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22", color=C["protect"], lw=.8),
                 zorder=4)
    axc.set_xlabel(r"Window-minimum $-\log_{10} P$", fontsize=7.6)
    axc.set_ylabel("Empirical CDF", fontsize=7.6)
    axc.tick_params(labelsize=7.2)
    axc.set_ylim(0, 1.03)
    axc.set_xlim(1.4, 8.6)
    # 图例放右下角纯白空白区，彻底避免蓝色竖线穿过图例
    axc.legend(fontsize=6.1, frameon=True, facecolor="white", edgecolor="#E2E5EA",
               framealpha=0.95, loc="lower right", handlelength=1.6)
    axc.set_title("Same-chromosome empirical null ECDF", fontsize=8.3, pad=8)
    axc.grid(color=C["grid"], lw=.5)
    axc.set_axisbelow(True)
    panel_label(axc, "c", x=-0.16, y=1.11)

    save(fig, "Fig14_locus_evidence", target_width_mm=178.0)
    print(f"(a) pQTL max={max(y for _,y in pq if y):.2f}  BBJ CRC max={max(y for _,y in bc if y):.2f}  "
          f"Lu CRC max={max(y for _,y in lu if y):.2f}")
    print(f"(b) {len(pts)} rows: SERPING1={sum(1 for p in pts if p[3])}, canonical={sum(1 for p in pts if not p[3])}")
    print(f"(c) null n={n:,}; BBJ obs={obs_bbj:.2f} top {pct*100:.1f}%")


if __name__ == "__main__":
    main()
