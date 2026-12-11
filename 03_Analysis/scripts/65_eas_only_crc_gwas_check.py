#!/usr/bin/env python3
"""SERPING1 位点在「东亚 only + 更大样本」CRC GWAS 里的位点级检验。

来源 GCST009869 = Lu et al., Cancer Epidemiol Biomarkers Prev 2020;29:477-486
(PMID 31826910)，23,572 例 / 48,700 对照，纯东亚，GWAS Catalog 公开。
N_eff = 4/(1/23572 + 1/48700) = 63,542  ≈ BBJ(8,305/159,386 -> 31,575) 的 2.01 倍。

⚠️ 该文件只有 p_value（beta/OR/SE/EAF 全 NA，已实测），所以**不能**做 Wald/IVW
   或 coloc；能做的只有「同一位点/同一区域在更大东亚样本里是否更强」的位点级检验。
   本脚本的输出就是为了把稿件 Limitation 里那句「no adequately powered East Asian-only
   CRC GWAS exists」改成可核查的准确说法。

跑法：python -I 03_Analysis/scripts/65_eas_only_crc_gwas_check.py
"""
import gzip
from pathlib import Path
from pyliftover import LiftOver

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
# 2026-12-11 audit：该文件 base_pair_location 与 hm_pos 均为 GRCh38（67_ 旧自证已报警）。
# 窗口过滤保持在 GRCh38（与 67_ 的 k=1050 分析集完全一致），落盘 pos_grch37 经 liftover 转真 hg19，
# 供 72_ panel a 与 hg19 的 coloc/BBJ 轨迹对齐。
LO19 = LiftOver(str(ROOT / "02_Data/GWAS/hg38ToHg19.over.chain.gz"))

def to_hg19(ch, pos38):
    res = LO19.convert_coordinate("chr" + str(ch), int(pos38))
    return (res[0][0].replace("chr", ""), res[0][1]) if res else (None, None)
GWAS = ROOT / "02_Data/GWAS/GCST009869/31826910-GCST009869-EFO_0005842.h.tsv.gz"
OUT_T = ROOT / "03_Analysis/data/gcst009869_serping1_locus.tsv"
OUT_L = ROOT / "03_Analysis/logs/gcst009869_serping1_locus.log"
OUT_L.parent.mkdir(parents=True, exist_ok=True)

# 稿件里出现过的全部位点（chr11 SERPING1 单倍型 + chr1 5p13.1 + chr8 阳性对照）
RSIDS = {
    "rs34052104": "CKB pQTL seq.13710.6 lead",
    "rs4926": "SERPING1 missense V480M",
    "rs28362951": "eQTLGen SERPING1 lead",
    "rs10896632": "ProteoNexus Olink lead",
    "rs78125584": "multi-instrument IV3",
    "rs117540908": "multi-instrument IV2",
    "rs3805487": "PRKAA1 cis-eQTL lead (5p13.1)",
    "rs13361707": "established 5p13.1 GC GWAS lead",
}
# GRCh37 SERPING1 lead rs34052104 = chr11:57,384,519；GRCh38 = 57,617,046（基因 hg19 约 57,362,000-57,385,500）
# 窗口与 67_matched_window_bbj_vs_lu.py 完全一致（±250kb，k=1050），
# 2026-12-11 audit 对齐：原 57.40Mb 起点比 67_ 窄 50kb，落盘 902 行与正文 1,050 不符。
WIN = ("11", 57_350_000, 57_850_000)
PRKAA1_WIN = ("5", 40_300_000, 41_100_000)  # 5p13.1 GRCh37（rs3805487 chr5:40,795,931；原误写 chr1）


def fnum(x):
    try:
        return float(x)
    except ValueError:
        return None


def main():
    log, hits, win_rows, prkaa_rows = [], [], [], []
    n_rows = n_parsed = n_badpos = 0
    with gzip.open(GWAS, "rt", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        # 2026-12-11 audit 修：原用 hm_pos 滤窗且落盘标 pos_grch37，但本文件
        # base_pair_location 与 hm_pos 均为 GRCh38，导致位点集与 67_ 不一致
        # （902/991 vs 1050）、72_ panel a 的 Lu 轨迹相对 hg19 参照右移 ~232kb。
        # 现用 variant_id/chromosome/base_pair_location（GRCh38）过滤，与
        # 67_matched_window_bbj_vs_lu.py 完全同口径；落盘经 liftover 转真 hg19。
        c_rs, c_ch, c_pos, c_p = ix["variant_id"], ix["chromosome"], ix["base_pair_location"], ix["p_value"]
        c_ea, c_oa, c_code = ix["hm_effect_allele"], ix["hm_other_allele"], ix["hm_code"]
        width = len(hdr)
        for line in fh:
            n_rows += 1
            r = line.rstrip("\n").split("\t")
            if len(r) != width:
                continue
            p = fnum(r[c_p])
            if p is None:
                continue
            n_parsed += 1
            rs = r[c_rs]
            if rs in RSIDS:
                hits.append((rs, r[c_ch], r[c_pos], r[c_ea], r[c_oa], p, r[c_code]))
            ch, pos = r[c_ch], fnum(r[c_pos])
            if pos is None:
                n_badpos += 1
                continue
            pos = int(pos)
            if ch == WIN[0] and WIN[1] <= pos <= WIN[2]:
                win_rows.append((rs, pos, r[c_ea], r[c_oa], p))
            elif ch == PRKAA1_WIN[0] and PRKAA1_WIN[1] <= pos <= PRKAA1_WIN[2]:
                prkaa_rows.append((rs, pos, r[c_ea], r[c_oa], p))

    log.append(f"GCST009869 (Lu 2020 CEBP, East-Asian-only CRC, 23,572/48,700)")
    log.append(f"rows read={n_rows:,}  with usable p={n_parsed:,}  unparseable pos={n_badpos:,}")
    log.append(f"N_eff = {4/(1/23572 + 1/48700):,.0f}  vs BBJ N_eff = "
               f"{4/(1/8305 + 1/159386):,.0f}  ratio = "
               f"{(4/(1/23572 + 1/48700))/(4/(1/8305 + 1/159386)):.2f}x")

    log.append("\n=== 稿件位点逐条命中 ===")
    log.append(f"{'rsID':<13}{'chr':>4}{'pos(GRCh38)':>13}  {'A1>A2':<10}{'p':>11}  hm_code  role")
    found = {h[0] for h in hits}
    for rs, ch, pos, ea, oa, p, code in sorted(hits, key=lambda x: x[5]):
        log.append(f"{rs:<13}{ch:>4}{pos:>13}  {(ea+'>'+oa):<10}{p:>11.3g}  {code:>7}  {RSIDS[rs]}")
    for rs, role in RSIDS.items():
        if rs not in found:
            log.append(f"{rs:<13}{'-':>4}{'-':>13}  {'-':<10}{'ABSENT':>11}  {'-':>7}  {role}")

    log.append(f"\n=== chr11:{WIN[1]:,}-{WIN[2]:,} 窗口（GRCh38 过滤，SERPING1 及邻居；落盘转 hg19）===")
    if win_rows:
        win_rows.sort(key=lambda x: x[4])
        lifted, n_fail = [], 0
        for rs, pos, ea, oa, p in win_rows:
            c19, p19 = to_hg19(WIN[0], pos)
            if p19 is None:
                n_fail += 1
                continue
            lifted.append((rs, p19, ea, oa, p))
        log.append(f"窗口内变体数 = {len(win_rows):,}（liftover 失败 {n_fail}）   min p = {win_rows[0][4]:.3g} @ {win_rows[0][0]} (hg38 {win_rows[0][1]:,} / hg19 {lifted[0][1]:,})")
        log.append("top 15 (hg19):")
        for rs, pos19, ea, oa, p in lifted[:15]:
            log.append(f"   {rs or '-':<14}{pos19:>12,}  {(ea or '-')+'>'+(oa or '-'):<9}{p:>11.3g}")
        OUT_T.write_text("rsid\tpos_grch37\teffect_allele\tother_allele\tp_value\n"
                         + "\n".join(f"{rs or '-'}\t{pos19}\t{ea or '-'}\t{oa or '-'}\t{p:.6g}"
                                     for rs, pos19, ea, oa, p in lifted) + "\n", encoding="utf-8")
        log.append(f"\n窗口全量已落盘 -> {OUT_T.name} ({len(lifted):,} 行，pos_grch37=真 hg19)")
    else:
        log.append("!!! 窗口内 0 个变体 —— SERPING1 区在该数据集中无覆盖，不可下任何结论 !!!")

    log.append(f"\n=== chr5:{PRKAA1_WIN[1]:,}-{PRKAA1_WIN[2]:,}（5p13.1，对照用；本数据集是 CRC 非 GC）===")
    if prkaa_rows:
        prkaa_rows.sort(key=lambda x: x[4])
        log.append(f"变体数 = {len(prkaa_rows):,}   min p = {prkaa_rows[0][4]:.3g} @ {prkaa_rows[0][0]}")
    else:
        log.append("窗口内 0 个变体")

    txt = "\n".join(log)
    print(txt)
    OUT_L.write_text(txt + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
