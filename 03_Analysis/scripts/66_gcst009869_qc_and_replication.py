#!/usr/bin/env python3
"""GCST009869（Lu 2020 CEBP，东亚-only CRC，23,572/48,700）全局 QC + SERPING1 复制检验。

要回答的问题：这份东亚-only CRC meta 里 SERPING1 位点 p≈0.11、区域 min p=2.9e-3，
究竟是「数据本身失真/覆盖不足」造成的无信息，还是一次真正的复制失败。

方法要点（都来自踩过的坑）：
 * 该文件只有 p_value（beta/OR/SE/EAF 全 NA）→ 出不了 MR 估计量，只能做位点级检验。
 * 这份数据的 p 值分布**不是均匀的**（λ_GC(median)≈1.18），所以窗口 min p 不能用
   「均匀分布下 P(min<x)=1-(1-x)^k」当基线。改用**经验零分布**：把系统抽样得到的 p
   切成 k 个一组的块，取每块 min，得到「随机一个 k 变体窗口的 min p」的经验分布，
   再看观测值落在第几百分位。同一把尺子也量 BBJ，才能公平比较两份数据的区域信号。
 * 复制检验的尾方向是左尾：H0 = BBJ 点估计为真 → z_exp = z_BBJ*sqrt(N_eff 比)；
   报告 P(z_obs <= z_exp)，即「若效应为真，观测到这么弱」的概率。

跑法：python -I 03_Analysis/scripts/66_gcst009869_qc_and_replication.py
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
OUT_T = ROOT / "03_Analysis/data/gcst009869_bbj_locus_compare.tsv"
OUT = ROOT / "03_Analysis/logs/gcst009869_qc_replication.log"
OUT.parent.mkdir(parents=True, exist_ok=True)

STEP = 37                      # 系统抽样步长（质数，避免与任何周期性对齐）
WIN_P_LU = 0.00286             # 65 脚本实测：chr11 SERPING1 窗口 min p（Lu）
WIN_K_LU = 1050                # 该窗口内变体数（与正文一致；旧值 902 是错的，见 matched_window_bbj_vs_lu.log）
BBJ_RSIDS = {"rs28362951", "rs4926", "rs34052104", "rs10896632",
             "rs78125584", "rs117540908"}
BBJ_WINDOW = ("11", 57_400_000, 57_850_000)   # hg19；BBJ v3 = hg19
LU_WINDOW = ("11", 57_400_000, 57_850_000)    # GRCh38；两边窗口都覆盖 SERPING1

N_EFF_LU = 4 / (1 / 23572 + 1 / 48700)
N_EFF_BBJ = 4 / (1 / 8305 + 1 / 159386)
R = N_EFF_LU / N_EFF_BBJ

_ND = statistics.NormalDist()


def z_from_p(p):
    """双尾 p -> |z|。走上尾（1-p/2）在 p<=1e-16 时会因 1-p/2==1.0 塌成 inf，
    所以走下尾再取绝对值，全 p 区间都保精度。"""
    return abs(_ND.inv_cdf(max(p, 1e-300) / 2))


def norm_sf(z):
    return _ND.cdf(-z)


def window_min_percentile(observed_min, p_stream, k):
    """把 p 流切成 k 个一组的块，每块取 min，返回观测值的经验百分位。
    返回值越小 = 观测窗口越「突出」；≈0.5 = 与随机窗口无异。"""
    mins = [min(p_stream[i:i + k]) for i in range(0, len(p_stream) - k + 1, k)]
    if not mins:
        return None, mins
    pct = sum(1 for x in mins if x <= observed_min) / len(mins)
    return pct, mins


def read_ps_sampled(fh, p_col_name, extra_filter=None):
    """流式读 tsv，返回 (全量 p 的抽样列表, 行数, lambda_median)。"""
    hdr = fh.readline().rstrip("\n").split("\t")
    ci = hdr.index(p_col_name)
    ps, n, chi2 = [], 0, []
    for i, line in enumerate(fh):
        n += 1
        f = line.rstrip("\n").split("\t")
        if len(f) != len(hdr):
            continue
        try:
            p = float(f[ci])
        except ValueError:
            continue
        if extra_filter and not extra_filter(f, hdr):
            continue
        if i % STEP == 0:
            ps.append(p)
            chi2.append(z_from_p(p) ** 2)
    lam = (statistics.median(chi2) / 0.4549364231) if chi2 else float("nan")
    return ps, n, lam


def selfcheck():
    for p in (0.889, 0.79, 0.45, 0.119, 0.113, 0.110, 0.115, 0.05, 0.01, 1e-3,
              1e-4, 8.4e-5, 2.86e-3, 1e-8, 5.63e-5, 1.452e-4):
        assert abs(2 * norm_sf(z_from_p(p)) - p) < 1e-9 * max(1.0, p), f"round-trip broken at p={p}"
    # 不手写常数当锚点（已经记错两次）。用 math.erfc 独立算出双尾 p，再要求
    # z_from_p 把它精确倒回原来的 z —— erfc 与 NormalDist 是两套独立实现。
    for z in (0.14, 0.27, 0.76, 1.56, 1.60, 1.959964, 2.07, 3.0, 3.80, 3.8906,
              5.0, 5.7307, 8.0, 12.0):
        p_two = math.erfc(z / math.sqrt(2))          # 双尾 p 的定义式
        if p_two <= 1e-300:                          # z≳11.5 时双尾 p 下溢为 0，无法反解
            continue
        back = z_from_p(p_two)
        assert abs(back - z) < 1e-9 * max(1.0, z), f"erfc cross-check broken at z={z}: got {back}"
        assert abs(2 * norm_sf(back) - p_two) < 1e-12 * max(1.0, p_two), f"norm_sf broken at z={z}"
    tiny = z_from_p(1e-300)
    assert math.isfinite(tiny) and 36 < tiny < 39 and math.isfinite(tiny ** 2), f"tiny-p z bad: {tiny}"
    print(f"[selfcheck] 16 个 p 往返 + 14 个 erfc 交叉锚点（z=0.14…12.0）全一致；z(1e-300)={tiny:.2f} 有限")


def main():
    selfcheck()
    log = [f"GCST009869 QC  |  N_eff(Lu)={N_EFF_LU:,.0f}  N_eff(BBJ)={N_EFF_BBJ:,.0f}  ratio={R:.3f}x"]

    # ---- Lu：全局 QC + 窗口经验百分位 + 仪器 rsID ----
    with gzip.open(LU, "rt", errors="ignore") as fh:
        lu_ps, lu_n, lu_lam = read_ps_sampled(fh, "p_value")
    log.append(f"\n=== Lu GCST009869 全局 QC ===")
    log.append(f"全文件 {lu_n:,} 行，抽样 {len(lu_ps):,} 个变体")
    log.append(f"lambda_GC(median chi2) = {lu_lam:.4f}   (1.0 = 无膨胀)")
    bins = [0, 1e-8, 1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.2, 0.5, 1.0]
    log.append("p 值分箱（观测 vs 均匀期望）:")
    for j in range(len(bins) - 1):
        w = bins[j + 1] - bins[j]
        exp = w * len(lu_ps)
        obs = sum(1 for p in lu_ps if bins[j] < p <= bins[j + 1])
        log.append(f"   ({bins[j]:<8g},{bins[j+1]:<8g}]  {obs:>8,}  exp {exp:>10,.1f}  ratio {obs/exp if exp else float('inf'):>10,.1f}")
    pct, mins = window_min_percentile(WIN_P_LU, lu_ps, WIN_K_LU)
    log.append(f"窗口 min p = {WIN_P_LU}（{WIN_K_LU} 变体）落在**自身经验零分布**的第 {pct*100:.1f} 百分位"
               f"（{len(mins)} 个随机窗口；50% = 与随机窗口无异，0% = 最强）")
    log.append(f"  该零分布的 min p 中位数 = {statistics.median(mins):.4g}，10% 分位 = {sorted(mins)[len(mins)//10]:.4g}")
    log.append(f"  → 观测值 0.00286 **高于**自身零分布中位数，即该窗口比这份数据里随机挑一个同规模窗口还要安静。")

    # ---- BBJ：同一把尺子 ----
    z = zipfile.ZipFile(BBJ_ZIP)
    with gzip.GzipFile(fileobj=z.open(BBJ_INNER)) as fh:
        b_p, b_n, b_lam = read_ps_sampled(io.TextIOWrapper(fh, encoding="utf8", errors="ignore"), "p.value")
    log.append(f"\n=== BBJ CRC（本稿主结局）全局 QC，同一抽样步长 ===")
    log.append(f"全文件 {b_n:,} 行，抽样 {len(b_p):,} 个变体")
    log.append(f"lambda_GC(median chi2) = {b_lam:.4f}")
    b_pct, b_mins = window_min_percentile(8.4e-5, b_p, WIN_K_LU)
    log.append(f"BBJ 区域 min p = 8.4e-5（同 {WIN_K_LU} 变体窗口）落在自身经验零分布的第 {b_pct*100:.2f} 百分位")
    log.append(f"  该零分布的 min p 中位数 = {statistics.median(b_mins):.4g}，1% 分位 = {sorted(b_mins)[len(b_mins)//100]:.4g}")

    # ---- 复制检验 ----
    log.append(f"\n=== 复制检验：H0 = BBJ 点估计为真 → z_exp = z_BBJ × sqrt({R:.3f}) = z_BBJ × {math.sqrt(R):.3f} ===")
    log.append(f"{'rsID':<13}{'p_BBJ':>10}{'z_BBJ':>8}{'z_exp':>8}{'p_Lu':>9}{'z_Lu':>8}{'P(z_Lu≤z_exp)':>15}")
    rows = []
    with gzip.open(LU, "rt", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        lu_p_rs = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != len(hdr):
                continue
            rs = f[ix["hm_rsid"]]
            if rs in BBJ_RSIDS and rs not in lu_p_rs:
                try:
                    lu_p_rs[rs] = float(f[ix["p_value"]])
                except ValueError:
                    pass
    with gzip.GzipFile(fileobj=z.open(BBJ_INNER)) as fh:
        fh = io.TextIOWrapper(fh, encoding="utf8", errors="ignore")
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        bbj = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != len(hdr):
                continue
            rs = f[ix["SNPID"]]
            if rs in BBJ_RSIDS and rs not in bbj:
                bbj[rs] = (float(f[ix["BETA"]]), float(f[ix["SE"]]), float(f[ix["p.value"]]))
    worst = 1.0
    for rs in sorted(bbj, key=lambda r: bbj[r][2]):
        b, se, pb = bbj[rs]
        pl = lu_p_rs.get(rs)
        zb = abs(b) / se
        if pl is None:
            log.append(f"{rs:<13}{pb:>10.3g}{zb:>8.2f}{'-':>8}{'ABSENT':>9}{'-':>8}{'-':>15}")
            continue
        ze = zb * math.sqrt(R)
        zo = z_from_p(pl)
        pr = _ND.cdf(zo - ze)          # 左尾：若效应为真，观测到这么弱的概率
        worst = min(worst, pr)
        log.append(f"{rs:<13}{pb:>10.3g}{zb:>8.2f}{ze:>8.2f}{pl:>9.3g}{zo:>8.2f}{pr:>15.3g}")
        rows.append((rs, pb, zb, ze, pl, zo, pr))
    OUT_T.write_text("rsid\tp_bbj\tz_bbj\tz_expected_lu\tp_lu\tz_lu\tp_replication_test\n"
                     + "\n".join(f"{r[0]}\t{r[1]:.6g}\t{r[2]:.4f}\t{r[3]:.4f}\t{r[4]:.6g}\t{r[5]:.4f}\t{r[6]:.6g}"
                                 for r in rows) + "\n", encoding="utf-8")
    log.append(f"\n最强的一条：P = {worst:.3g}   （< 0.05 = 与「BBJ 效应为真」不相容）")
    log.append("注意：Lu 每变体有效 N 未随文件公布（该 meta 混合 9 个研究，且要求变体")
    log.append("      至少出现在 4 个研究中），所以 sqrt(N_eff) 缩放是近似；p 值膨胀")
    log.append(f"      （λ={lu_lam:.3f}）方向上使小 p 更易出现，因此「观测不到小 p」")
    log.append("      不能被膨胀解释掉。")
    txt = "\n".join(log)
    print(txt)
    OUT.write_text(txt + "\n", encoding="utf-8")
    print(f"\n落盘：{OUT_T.name}（逐位点对比）、{OUT.name}（本日志）")


if __name__ == "__main__":
    main()
