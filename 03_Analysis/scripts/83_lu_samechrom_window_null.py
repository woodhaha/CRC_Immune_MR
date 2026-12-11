#!/usr/bin/env python3
"""给 GCST009869 (Lu 2020) 重做区域零分布：**同染色体、基因组上连续**的 k 变体窗口。

为什么需要（2026-12-11 paper-reviewers R1 Major）：67_ 用「系统抽样后每 k 个一组取 min」
当 Lu 零分布（中位 6.74e-5）。那 k 个变体来自全基因组随机散布（每块横跨 ~15-20Mb），
含真实 CRC 位点 + 尾部膨胀，零分布被污染偏小，让观测 2.857e-3 显得「第 100 百分位」。
70_ 早已为 BBJ 否定这种构造并改用连续窗口；本脚本对 Lu 做同样的事。

GCST009869 坐标为 GRCh38（65_/67_ 已确认）。K=1050（67_ 实测 SERPING1 窗口变体数）。
已知 CRC 位点用 70_ 的 hg19 清单经 hg19ToHg38 liftover 转 hg38，±500kb 整段剔除。
观测 = chr11:57,350,000-57,850,000 (hg38) 窗口 min p = 0.002857。

跑法：python -I 03_Analysis/scripts/83_lu_samechrom_window_null.py
"""
import gzip
import statistics
from pathlib import Path
from pyliftover import LiftOver

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
LU = ROOT / "02_Data/GWAS/GCST009869/31826910-GCST009869-EFO_0005842.h.tsv.gz"
OUT = ROOT / "03_Analysis/logs/lu_samechrom_window_null.log"
OUT_T = ROOT / "03_Analysis/data/gcst009869_contiguous_window_null.tsv"
OUT.parent.mkdir(parents=True, exist_ok=True)

K = 1050
OBS = 0.002857
SERP = ("11", 57_350_000, 57_850_000)   # hg38 分析窗口
PAD = 500_000

# 70_ 的已知 CRC 主位点（hg19），liftover 到 hg38。
# 30 条 = 28 个报告位点 + 2 个 SERPING1 窗口锚点（chr11:57350000/57605000，
# 70_ 原标注"本稿窗口"/"SERPING1 gene"，与 SERP 窗口剔除冗余；Round 2 R3m6 核实）。
KNOWN_HG19 = {
    "1": [5775000, 11470000, 59150000, 67190000, 236040000],
    "3": [59000000],
    "6": [6000000, 41180000, 160900000],
    "7": [74170000],
    "8": [114258000, 115500000],
    "10": [6070000, 88400000],
    "11": [57350000, 57605000, 108220000],
    "12": [56700000, 125400000],
    "14": [55600000],
    "15": [48400000, 48900000],
    "16": [68850000],
    "17": [7500000, 61500000],
    "18": [21000000, 46700000],
    "19": [48000000],
    "20": [33600000, 62100000],
}
lo38 = LiftOver(str(ROOT / "02_Data/GWAS/hg19ToHg38.over.chain.gz"))
KNOWN = {}
_fails = 0
for ch, poss in KNOWN_HG19.items():
    lifted = []
    for p in poss:
        r = lo38.convert_coordinate("chr" + ch, p)
        if r:
            lifted.append(r[0][1])
        else:
            _fails += 1
    KNOWN[ch] = lifted
assert _fails == 0, f"{_fails} known-loci liftover failures must be surfaced, not silently dropped"


def excluded(ch, lo, hi):
    if ch == SERP[0] and lo <= SERP[2] and hi >= SERP[1]:
        return True
    for pos in KNOWN.get(ch, []):
        if lo <= pos + PAD and hi >= pos - PAD:
            return True
    return False


def main():
    log = [f"Lu (GCST009869, GRCh38) 同染色体连续窗口零分布（k={K:,}，剔除 SERPING1 窗口及已知 CRC 位点 ±{PAD:,}bp）"]
    # 文件非位置升序（2026-12-11 实测递增/递减各半）→ 全量读入按 (chr,pos) 排序后切块
    rows = []
    n_rows = 0
    with gzip.open(LU, "rt", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != len(hdr):
                continue
            n_rows += 1
            try:
                ch = int(f[ix["chromosome"]]); pos = int(float(f[ix["base_pair_location"]])); p = float(f[ix["p_value"]])
            except ValueError:
                continue
            rows.append((ch, pos, p))
    rows.sort(key=lambda t: (t[0], t[1]))
    log.append(f"扫描 {n_rows:,} 行， usable {len(rows):,}，已按 (chr,pos) 排序")

    mins, dropped, nchr = [], 0, 0
    buf, cur_ch, span_lo, span_hi = [], None, None, None
    for ch, pos, p in rows:
        ch = str(ch)
        if ch != cur_ch:
            if buf and not excluded(cur_ch, span_lo, span_hi):
                mins.append(min(pp for _, pp in buf))
            if cur_ch is not None:
                nchr += 1
            buf, cur_ch, span_lo, span_hi = [], ch, None, None
        if span_lo is None:
            span_lo = pos
        span_hi = pos
        buf.append((pos, p))
        if len(buf) == K:
            if excluded(ch, span_lo, span_hi):
                dropped += 1
            else:
                mins.append(min(pp for _, pp in buf))
            buf, span_lo, span_hi = [], None, None
    if buf and not excluded(cur_ch, span_lo, span_hi):
        mins.append(min(pp for _, pp in buf))

    log.append(f"扫描 {n_rows:,} 行，{nchr} 条染色体，得到 {len(mins):,} 个干净窗口（剔除 {dropped:,} 个含已知位点/SERPING1 的窗口）")
    srt = sorted(mins)
    med = srt[len(srt)//2]
    q05, q01 = srt[max(0, int(len(srt)*0.05))], srt[max(0, int(len(srt)*0.01))]
    pct = sum(1 for m in mins if m <= OBS) / len(mins)
    theo = 1 - 0.5 ** (1 / K)
    log.append(f"零分布：中位 min p = {med:.4g}   5% 分位 = {q05:.4g}   1% 分位 = {q01:.4g}")
    log.append(f"k={K} 独立均匀 p 之 min 理论中位数 = {theo:.4g}（连续窗口含 LD，有效独立数 << k，实测应偏大=保守）")
    log.append(f"观测 SERPING1 窗口 min p = {OBS:.4g}")
    log.append(f"  连续窗口零分布百分位 = {pct*100:.2f}%   （0%=最强，50%=与随机窗口无异）")
    log.append(f"  旧抽样块零分布中位 6.74e-5 / 百分位 100% 系构造无效（块横跨 ~15-20Mb 含真位点），本连续窗口版取代它。")
    OUT.write_text("\n".join(log) + "\n", encoding="utf-8")
    OUT_T.write_text("metric\tvalue\n" + f"k_window\t{K}\nobserved_min_p\t{OBS}\nnull_median_min_p\t{med:.6g}\n"
                     + f"null_q05\t{q05:.6g}\nnull_q01\t{q01:.6g}\nempirical_percentile\t{pct:.6f}\n"
                     + f"n_clean_windows\t{len(mins)}\nn_dropped\t{dropped}\nuniform_theoretical_median\t{theo:.6g}\n",
                     encoding="utf-8")
    print("\n".join(log))


if __name__ == "__main__":
    main()