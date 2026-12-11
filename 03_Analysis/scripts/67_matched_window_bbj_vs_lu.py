#!/usr/bin/env python3
"""BBJ vs GCST009869 的**同窗口、各自 k**配对区域检验。

为什么需要这个：66 脚本给两份数据都套了 k=902（Lu 窗口内的变体数）。但 BBJ 全基因组
13.4M 行、Lu 只有 8.86M 行，同一物理窗口里的变体数不同 —— k 不同，多重比较惩罚就不同，
直接比 min p 会系统性高估 BBJ 的区域显著性。本脚本对两份数据各用自己窗口内真实变体数。

坐标 build（2026-12-11 audit 实测确认）：
 * BBJ hum0197 v3 的 POS 是 hg19；
 * GCST009869 的 chromosome/base_pair_location 与 hm_pos **均为 GRCh38**
   （原 docstring 误称原始列为 GRCh37，自证报警「不一致」即由此而来）。
   窗口数值 57.35-57.85Mb 对 BBJ 按 hg19、对 Lu 按 hg38 应用；两窗口均 500kb
   且含 SERPING1 核心，各自对自身全基因组经验零分布校准，比较不受 build 影响。
   用 rs34052104 的已知对应关系（hg38 57,617,046 ↔ hg19 57,384,519，
   offset +232,527）自证列没读错。65_ 落盘已 liftover 转真 hg19 供图对齐。

跑法：python -I 03_Analysis/scripts/67_matched_window_bbj_vs_lu.py
"""
import gzip
import io
import math
import statistics
import zipfile
from pathlib import Path

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
LU = ROOT / "02_Data/GWAS/GCST009869/31826910-GCST009869-EFO_0005842.h.tsv.gz"
BBJ_ZIP = ROOT / "02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
OUT = ROOT / "03_Analysis/logs/matched_window_bbj_vs_lu.log"
OUT_T = ROOT / "03_Analysis/data/gcst009869_bbj_matched_window.tsv"
OUT.parent.mkdir(parents=True, exist_ok=True)

# SERPING1 hg19 = chr11:57,583,268-57,605,131；取 ±250kb 窗口
CHR, LO, HI = "11", 57_350_000, 57_850_000
STEP = 37          # 经验零分布的系统抽样步长（与 66 一致）
RSIDS = {"rs34052104", "rs4926", "rs28362951", "rs10896632", "rs78125584", "rs117540908"}


def scan(fh, chr_col, pos_col, rs_col, p_col):
    """单遍流式扫描：返回 (窗口内 [(rs,pos,p)], 抽样 p 列表, 总行数, 锚点位的两套坐标)."""
    hdr = fh.readline().rstrip("\n").split("\t")
    i_c, i_p = hdr.index(chr_col), hdr.index(pos_col)
    i_r, i_q = hdr.index(rs_col), hdr.index(p_col)
    i_hp = hdr.index("hm_pos") if "hm_pos" in hdr else None
    win, ps, n, anchor = [], [], 0, {}
    for i, line in enumerate(fh):
        n += 1
        f = line.rstrip("\n").split("\t")
        if len(f) != len(hdr):
            continue
        try:
            p = float(f[i_q])
        except ValueError:
            continue
        # 经验零分布要用**全基因组**的系统抽样 p，不能只用窗口内的（否则零分布
        # 本身就是这个位点的信号，检验自我循环）
        if i % STEP == 0:
            ps.append(p)
        if f[i_c] != CHR:
            continue
        try:
            pos = int(float(f[i_p]))
        except ValueError:
            continue
        rs = f[i_r]
        if rs in RSIDS and rs not in anchor:
            anchor[rs] = (pos, f[i_hp] if i_hp is not None else "-", p)
        if LO <= pos <= HI:
            win.append((rs, pos, p))
    return win, ps, n, anchor


def block_min_pctl(win_min, k, ps):
    """用同一窗口规模的块，在**同一条 chr 抽样 p 流**上构造经验零分布。"""
    if len(ps) < 2 * k:
        return None, 0
    mins = [min(ps[i:i + k]) for i in range(0, len(ps) - k + 1, k)]
    if not mins:
        return None, 0
    return sum(1 for x in mins if x <= win_min) / len(mins), len(mins)


def main():
    log = [f"窗口 chr{CHR}:{LO:,}-{HI:,}（BBJ 按 hg19 应用；Lu 文件坐标为 GRCh38，同数值窗口，见坐标自证），SERPING1 hg19 = 57,583,268-57,605,131"]

    with gzip.open(LU, "rt", errors="ignore") as fh:
        lu_win, lu_ps, lu_n, lu_anchor = scan(fh, "chromosome", "base_pair_location", "variant_id", "p_value")
    z = zipfile.ZipFile(BBJ_ZIP)
    with io.TextIOWrapper(gzip.GzipFile(fileobj=z.open(BBJ_INNER)), encoding="utf8", errors="ignore") as fh:
        b_win, b_ps, b_n, b_anchor = scan(fh, "CHR", "POS", "SNPID", "p.value")

    log.append("\n=== 坐标自证（列没读错）===")
    a = lu_anchor.get("rs34052104"); b = b_anchor.get("rs34052104")
    # 2026-12-11 audit 确认：该文件 base_pair_location 与 hm_pos 均为 GRCh38（原自证误设 hg19 期望而报警）。
    # Lu 窗口按 hg38 57.35-57.85Mb（=hg19 约 57.12-57.62Mb），BBJ 窗口按 hg19 57.35-57.85Mb；
    # 两窗口均 500kb 且含 SERPING1 核心，各自对**自身全基因组**经验零分布校准，比较不受 build 影响。
    # 65_ 落盘已 liftover 转真 hg19 供 72_ panel a 对齐。
    log.append(f"rs34052104  Lu base_pair_location(GRCh38) = {a[0]:,}  Lu hm_pos(GRCh38) = {int(a[1]):,}  期望 hg38 57,617,046")
    log.append(f"rs34052104  BBJ pos(hg19) = {b[0]:,}  期望 hg19 57,384,519 -> {'一致' if a[0] == 57_617_046 and b[0] == 57_384_519 else '**不一致，别用这份结果**'}")

    log.append("\n=== 同窗口、各自 k ===")
    log.append(f"{'dataset':<10}{'k(窗口变体)':>12}{'min p':>12}{'经验零分布中位 min p':>22}{'百分位':>10}{'块数':>8}")
    res = {}
    for name, win, ps in (("BBJ", b_win, b_ps), ("Lu", lu_win, lu_ps)):
        if not win:
            log.append(f"{name:<10}  窗口内 0 个变体 —— 无覆盖，不可下结论")
            continue
        k = len(win)
        wmin = min(p for _, _, p in win)
        pctl, nblk = block_min_pctl(wmin, k, ps)
        med = None
        if nblk:
            mins = [min(ps[i:i + k]) for i in range(0, len(ps) - k + 1, k)]
            med = statistics.median(mins)
        res[name] = (k, wmin, pctl, med)
        # 宽度说明符只能作用于字符串，不能作用于 f-string 里的条件表达式 -> 先转 str
        med_s = f"{med:.3g}" if med else "-"
        pct_s = f"{pctl * 100:.2f}%" if pctl is not None else "-"
        log.append(f"{name:<10}{k:>12,}{wmin:>12.3g}{med_s:>22}{pct_s:>10}{nblk:>8,}")

    log.append("\n=== 逐仪器位点（两份数据、同一位点）===")
    log.append(f"{'rsID':<13}{'hg19 pos':>12}{'p_BBJ':>12}{'p_Lu':>12}{'Δlog10(p)':>12}")
    for rs in sorted(RSIDS, key=lambda r: b_anchor.get(r, (0, 0, 1))[2]):
        ba, la = b_anchor.get(rs), lu_anchor.get(rs)
        if not ba or not la:
            log.append(f"{rs:<13}{'-':>12}{(f'{ba[2]:.3g}' if ba else 'ABSENT'):>12}"
                       f"{(f'{la[2]:.3g}' if la else 'ABSENT'):>12}{'-':>12}")
            continue
        d = (math.log10(la[2]) - math.log10(ba[2])) if (la[2] > 0 and ba[2] > 0) else float("nan")
        log.append(f"{rs:<13}{ba[0]:>12,}{ba[2]:>12.3g}{la[2]:>12.3g}{d:>+12.2f}")

    if "BBJ" in res and "Lu" in res:
        kb, lb = res["BBJ"][0], res["BBJ"][1]
        kl, ll = res["Lu"][0], res["Lu"][1]
        log.append(f"\n结论：窗口变体数 BBJ k={kb:,} vs Lu k={kl:,}（密度差 {kb/kl:.2f}×，"
                   f"所以 66 脚本共用 k=902 确实是错的）。")
        log.append(f"区域 min p：BBJ {lb:.3g}（自身零分布第 {res['BBJ'][2]*100:.2f}% 百分位）"
                   f" vs Lu {ll:.3g}（第 {res['Lu'][2]*100:.1f}% 百分位）。")
        log.append("百分位越小 = 该区域相对自己数据集的背景越突出。")

    OUT_T.write_text(
        "dataset\tk_window\tmin_p\tnull_median_min_p\tempirical_percentile\n"
        + "\n".join(f"{n}\t{v[0]}\t{v[1]:.6g}\t{(v[3] if v[3] else float('nan')):.6g}\t{(v[2] if v[2] is not None else float('nan')):.6f}"
                    for n, v in res.items()) + "\n", encoding="utf-8")
    txt = "\n".join(log)
    print(txt)
    OUT.write_text(txt + "\n", encoding="utf-8")
    print(f"\n落盘：{OUT.name} / {OUT_T.name}")


if __name__ == "__main__":
    main()
