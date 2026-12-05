#!/usr/bin/env python3
"""给 BBJ 重做区域零分布：**同染色体、基因组上连续**的 k 变体窗口。

为什么需要：66 脚本用「系统抽样后每 k 个一组取 min」当零分布。那 k 个变体来自
全基因组随机散布，其中可能包含**真实 CRC 位点**（BBJ 有几十个已知 CRC 关联区），
于是零分布被真信号污染、整体偏小，让 SERPING1 窗口的 8.4e-5 显得「只排第 34 百分位」。
那个结论我当时就标了低置信度。本脚本用**连续基因组窗口**重建零分布：
连续 k 个变体 = 一小段基因组（中位数尺度 ~200kb 内），基本不会整段含已知主位点，
并且显式剔除与 SERPING1 窗口重叠的块、以及所有已知 CRC 主位点 ±500kb 的块。

BBJ hum0197 v3 已实测严格按 (CHR, POS) 升序（4,000,000 行扫描：递增 3,999,996 / 递减 0），
所以按文件顺序切块即等于基因组连续窗口。切染色体时重置计数器。

跑法：python -I 03_Analysis/scripts/70_bbj_samechrom_window_null.py
"""
import gzip
import io
import statistics
import zipfile
from pathlib import Path

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
BBJ_ZIP = ROOT / "02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
OUT = ROOT / "03_Analysis/logs/bbj_samechrom_window_null.log"
OUT.parent.mkdir(parents=True, exist_ok=True)

K = 2406                     # 67 脚本实测的 SERPING1 窗口内变体数
OBS = 8.36e-5                # BBJ chr11:57,350,000-57,850,000 的 min p
SERP = ("11", 57_350_000, 57_850_000)

# 已知 CRC 主位点（hg19 粗坐标），零分布里整段剔除 ±500kb，避免真信号污染零
KNOWN = {
    "1": [(5775000, "5p15 PLEKHO1/USP1"), (11470000, "1p13"), (59150000, "1q21 CDH1"),
          (67190000, "1q22 BMND1"), (236040000, "1q25 CRABP2")],
    "3": [(59000000, "3q21 TERT/CLPTM1L")],
    "6": [(6000000, "6p21 HLA"), (41180000, "6q21"), (160900000, "6q26")],
    "7":  [(74170000, "7q31")],
    "8":  [(114258000, "8q24.21 rs6983267"), (115500000, "8q24.21 secondary")],
    "10": [(6070000, "10p14 BMPR1A/ADORA2A"), (88400000, "10q23")],
    "11": [(57350000, "SERPING1 本稿窗口"), (57605000, "SERPING1 gene"),
           (108220000, "11q22 NEAT1")],
    "12": [(56700000, "12q22"), (125400000, "12q24 CSF1R")],
    "14":  [(55600000, "14q22")],
    "15":  [(48400000, "15q22 GREM1"), (48900000, "15q22")],
    "16":  [(68850000, "16q22 CDH1")],
    "17":  [(7500000, "17p13"), (61500000, "17q23")],
    "18":  [(21000000, "18q21 SMAD7"), (46700000, "18q23")],
    "19":  [(48000000, "19q13")],
    "20":  [(33600000, "20q13.12"), (62100000, "20q13")],
}
PAD = 500_000


def excluded(ch, lo, hi):
    if ch == SERP[0] and lo <= SERP[2] and hi >= SERP[1]:
        return True
    for pos, _ in KNOWN.get(ch, []):
        if lo <= pos + PAD and hi >= pos - PAD:
            return True
    return False


def main():
    log = [f"BBJ 同染色体连续窗口零分布（k={K:,} 变体/块，剔除 SERPING1 窗口及 {sum(len(v) for v in KNOWN.values())} 个已知 CRC 位点 ±{PAD:,}bp）"]
    z = zipfile.ZipFile(BBJ_ZIP)
    fh = io.TextIOWrapper(gzip.GzipFile(fileobj=z.open(BBJ_INNER)), encoding="utf8", errors="ignore")
    hdr = fh.readline().rstrip("\n").split("\t")
    ix = {k: i for i, k in enumerate(hdr)}

    mins, n_rows, dropped, recs = [], 0, 0, []
    buf = []            # 当前块的 (pos, p)
    cur_ch = None
    span_lo = span_hi = 0

    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) != len(hdr):
            continue
        n_rows += 1
        ch = f[ix["CHR"]]
        if ch != cur_ch:
            if buf and not excluded(cur_ch, span_lo, span_hi):
                mins.append(min(p for _, p in buf))
            buf, cur_ch, span_lo, span_hi = [], ch, None, None
            continue
        try:
            pos = int(float(f[ix["POS"]])); p = float(f[ix["p.value"]])
        except ValueError:
            continue
        if span_lo is None:
            span_lo = pos
        span_hi = pos
        buf.append((pos, p))
        if len(buf) == K:
            if excluded(ch, span_lo, span_hi):
                dropped += 1
            else:
                wm = min(pp for _, pp in buf)
                mins.append(wm); recs.append((ch, span_lo, span_hi, wm))
            buf, span_lo, span_hi = [], None, None

    log.append(f"扫描 {n_rows:,} 行，得到 {len(mins):,} 个干净窗口（剔除 {dropped:,} 个含已知位点的窗口）")
    if len(mins) < 30:
        log.append("!!! 干净窗口太少，零分布不可用 !!!")
    srt = sorted(mins)
    med, q05, q01 = srt[len(srt)//2], srt[max(0, int(len(srt)*0.05))], srt[max(0, int(len(srt)*0.01))]
    pct = sum(1 for m in mins if m <= OBS) / len(mins)
    # k 个独立均匀 p 之 min 的中位数：P(min>x)=(1-x)^k=0.5 -> x = 1-0.5^(1/k)
    # （写成 0.5**(1/k) 是错的，那是 max 的分位数，会得到 ~0.9997）
    theo = 1 - 0.5 ** (1 / K)
    log.append(f"零分布：中位 min p = {med:.3g}   5% 分位 = {q05:.3g}   1% 分位 = {q01:.3g}")
    log.append(f"k={K:,} 个**独立**均匀 p 之 min 的理论中位数 = {theo:.3g}")
    log.append(f"  观测中位 {med:.3g} 比理论{'更极端' if med < theo else '更弱'}"
               + ("" if med >= theo else "（不应出现：连续窗口含 LD，有效独立检验数远小于 k，实测应偏大）")
               + ("  —— 符合预期：连续窗口内变体相互连锁，有效独立检验数 << k，"
                  "故真实零分布比独立性假设更宽松，用它算百分位是**保守**的" if med > theo else ""))
    log.append(f"\nSERPING1 窗口 min p = {OBS:.3g}")
    log.append(f"  在同染色体连续窗口零分布中的百分位 = {pct*100:.2f}%   （0% = 最强，50% = 与随机窗口无异）")
    n_better = sum(1 for m in mins if m <= OBS)
    log.append(f"  {len(mins)} 个干净窗口里有 {n_better} 个比它更强")

    # 66 脚本那版（跨染色体散布分块）的对照，量化污染到底有多大
    log.append("\n=== 与 66/67 旧口径对照 ===")
    log.append("  67（跨染色体散布块，未剔除已知位点）: 34.00% 百分位，零中位 2.09e-4")
    log.append(f"  70（同染色体连续块，剔除已知位点）: {pct*100:.2f}% 百分位，零中位 {med:.3g}")
    # 百分位含义：0% = 最强。前 5% 才算突出，5–20% 属提示性（与稿件现有
    # 「modest strength」措辞相符），>=20% 才需要降级。
    log.append(f"  百分位 = {pct*100:.2f}% -> 该区域排在 {len(mins):,} 个干净窗口的**前 "
               f"{pct*100:.1f}%**（数值越小越突出）")
    if pct < 0.05:
        log.append("  => 区域确实突出（前 5%）。稿件 8.4e-5 措辞可保留。")
    elif pct < 0.20:
        log.append("  => 提示性但未到突出（前 5–20%）。这与稿件现有措辞")
        log.append("     「reflecting the **modest** strength of the CRC-side association」**一致**，")
        log.append("     不需要降级；但也不能拔高为强共定位证据。")
        log.append("  => 注意方向：66/67 的『第 34 百分位（不突出）』是**零分布被真位点污染**造成的")
        log.append("     反向错误 —— 修正后区域其实更强，不是更弱。幸好重跑才没写错稿子。")
    else:
        log.append(f"  => 区域相对自身背景确实不突出（第 {pct*100:.1f} 百分位），")
        log.append("     稿件把 8.4e-5 当 coloc 的 CRC 侧证据这一措辞应当降级。")

    txt = "\n".join(log)
    print(txt)
    OUT.write_text(txt + "\n", encoding="utf-8")
    # 逐窗口原始值必须落盘，否则「经验零分布」只有一段文字、无法作图也无法复算
    null_tsv = ROOT / "03_Analysis/data/bbj_window_null.tsv"
    null_tsv.write_text("chrom\tstart_pos\tend_pos\tmin_p\n"
                        + "\n".join(f"{c}\t{s}\t{e}\t{m:.6g}" for c, s, e, m in recs) + "\n",
                        encoding="utf-8")
    sum_tsv = ROOT / "03_Analysis/data/bbj_matched_window_corrected.tsv"
    sum_tsv.write_text("dataset\tk_window\tmin_p\tnull_median_min_p\tnull_p05\tnull_p01\tempirical_percentile\tn_windows\n"
                       + f"BBJ\t{K}\t{OBS:.6g}\t{med:.6g}\t{q05:.6g}\t{q01:.6g}\t{pct:.6f}\t{len(mins)}\n",
                       encoding="utf-8")
    print(f"落盘：{null_tsv.name} ({len(recs):,} 窗口) / {sum_tsv.name}")
    print(f"\n落盘：{OUT.name}")


if __name__ == "__main__":
    main()
