#!/usr/bin/env python3
"""阳性对照：GCST009869（Lu 2020，东亚-only CRC）测不测得出**已确立的** CRC 常见位点？

为什么这一步是必须的：66/67 脚本的核心结论是「SERPING1 位点在 Lu 里彻底沉默
（区域 min p 落在自身零分布第 100 百分位）」。但这个推论只有在 Lu 这份数据
**有能力检出真实 CRC 关联**时才成立。如果它连 8q24.21 这类金标准位点都是 null，
那 SERPING1 的沉默就只是这份数据的检验力不足，不构成任何证据。

判据：金标准位点里至少要有若干条在 Lu 达到 p<5e-8（或至少 p<1e-4 且方向明确），
且 Lu 的命中情况与 BBJ 一致。若全部 null -> 66/67 的复制结论作废，只用来说
「该资源不可用」。

跑法：python -I 03_Analysis/scripts/68_positive_control_loci.py
"""
import gzip
import io
import statistics
import zipfile
from pathlib import Path

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
LU = ROOT / "02_Data/GWAS/GCST009869/31826910-GCST009869-EFO_0005842.h.tsv.gz"
BBJ_ZIP = ROOT / "02_Data/GWAS/hum0197.v3.BBJ.CC.v1.zip"
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
OUT = ROOT / "03_Analysis/logs/positive_control_loci.log"
OUT.parent.mkdir(parents=True, exist_ok=True)

# 反复确认的 CRC 常见易感位点（GECCO/CCFR/Asia 多报告），chr 为 hg19 所在染色体
LOCI = {
    "rs6983267":  ("8",  "8q24.21 (MYC enhancer)"),
    "rs4779584":  ("15", "15q22 GREM1"),
    "rs10795668": ("10", "10p14 BMPR1A/ADORA2A"),
    "rs4926":     ("11", "SERPING1 V480M   << 本稿位点"),
    "rs34052104": ("11", "SERPING1 pQTL    << 本稿位点"),
    "rs3805487":  ("1",  "5p13.1 PRKAA1/PTGER4  << 本稿次要发现"),
    "rs10936599": ("3",  "3q21 TERT/CLPTM1L"),
    "rs6469275":  ("17", "17q21 TCF7L2?"),
    "rs9929218":  ("16", "16q22.2 CDH1"),
    "rs11169552": ("1",  "1q21 CDH1 region"),
}
ND = statistics.NormalDist()


def z_from_p(p):
    return abs(ND.inv_cdf(max(p, 1e-300) / 2))


def scan(path_opener, rsid_col, p_col, want):
    fh = path_opener()
    hdr = fh.readline().rstrip("\n").split("\t")
    ri, pi = hdr.index(rsid_col), hdr.index(p_col)
    out, n = {}, 0
    for line in fh:
        n += 1
        f = line.rstrip("\n").split("\t")
        if len(f) <= max(ri, pi):
            continue
        rs = f[ri]
        if rs in want and rs not in out:
            try:
                out[rs] = float(f[pi])
            except ValueError:
                pass
        if len(out) == len(want):
            break
    return out, n


def main():
    log = ["阳性对照：Lu GCST009869 vs BBJ hum0197.v3.CC，已确立 CRC 位点"]
    lu, lu_n = scan(lambda: gzip.open(LU, "rt", errors="ignore"), "hm_rsid", "p_value", LOCI)
    z = zipfile.ZipFile(BBJ_ZIP)
    bb, bb_n = scan(lambda: io.TextIOWrapper(gzip.GzipFile(fileobj=z.open(BBJ_INNER)),
                                             encoding="utf8", errors="ignore"),
                    "SNPID", "p.value", LOCI)

    log.append(f"\n{'rsID':<13}{'chr':>4}  {'locus':<36}{'p_BBJ':>11}{'p_Lu':>11}{'z_Lu':>7}  Lu判定")
    hits = 0
    for rs, (ch, loc) in LOCI.items():
        b, l = bb.get(rs), lu.get(rs)
        if l is None:
            verdict = "ABSENT(无覆盖)"
            zs = "-"
        else:
            zs = f"{z_from_p(l):.2f}"
            if l < 5e-8:
                verdict, hits = "全基因组显著 ✓", hits + 1
            elif l < 1e-4:
                verdict = "提示性 (p<1e-4)"
            elif l < 0.05:
                verdict = "名义 (p<0.05)"
            else:
                verdict = "null"
        log.append(f"{rs:<13}{ch:>4}  {loc:<36}"
                   f"{(f'{b:.3g}' if b else 'ABSENT'):>11}"
                   f"{(f'{l:.3g}' if l else 'ABSENT'):>11}{zs:>7}  {verdict}")

    covered = [r for r in LOCI if lu.get(r) is not None]
    gold = [r for r in ("rs6983267", "rs4779584", "rs10795668", "rs10936599") if lu.get(r) is not None]
    gold_sig = [r for r in gold if lu[r] < 5e-8]
    gold_nom = [r for r in gold if lu[r] < 0.05]
    log.append(f"\n金标准位点（排除 SERPING1/PRKAA1 本稿位点）有覆盖 {len(gold)}/4")
    log.append(f"  其中 Lu 达 p<5e-8: {len(gold_sig)} 个 {gold_sig or '（无）'}")
    log.append(f"  其中 Lu 达 p<0.05: {len(gold_nom)} 个 {gold_nom or '（无）'}")
    log.append(f"\nBBJ 里这些金标准位点的 p: " + ", ".join(f"{r}={bb.get(r, float('nan')):.3g}" for r in gold if r in bb))

    if len(gold_sig) >= 2:
        log.append("\n=> Lu 数据**能**检出真实 CRC 位点 -> SERPING1 的沉默是有信息量的阴性，")
        log.append("   66/67 的复制失败结论成立。")
    elif len(gold_nom) >= 2:
        log.append("\n=> 部分可用：Lu 能给出金标准位点的名义信号但不到全基因组显著，")
        log.append("   说明其检验力/质量有限。SERPING1 的完全沉默仍偏向真实阴性，")
        log.append("   但措辞须降级为『未见支持证据』而非『与效应的量级不相容』。")
    else:
        log.append("\n=> ⚠️ Lu 连金标准 CRC 位点都测不出来 -> 这份数据不可用作复制检验，")
        log.append("   66/67 关于复制失败的推论**作废**，只能用来证明『该资源只有 p 值、")
        log.append("   且质量不足以做位点级复现』，据此修正稿件 Limitation 的措辞。")

    txt = "\n".join(log)
    print(txt)
    OUT.write_text(txt + "\n", encoding="utf-8")
    rows = []
    for rs, (ch, loc) in LOCI.items():
        b, l = bb.get(rs), lu.get(rs)
        rows.append(f"{rs}\t{ch}\t{loc}\t{b if b is not None else 'NA'}\t"
                    f"{l if l is not None else 'NA'}\t"
                    f"{z_from_p(l) if l is not None else 'NA'}")
    tsv = ROOT / "03_Analysis/data/positive_control_loci.tsv"
    tsv.write_text("rsid\tchr\tlocus\tp_bbj\tp_lu\tz_lu\n" + "\n".join(rows) + "\n", encoding="utf-8")
    print(f"落盘：{OUT.name} / {tsv.name} ({len(rows)} 行)")
    print(f"\n落盘：{OUT.name}")


if __name__ == "__main__":
    main()
