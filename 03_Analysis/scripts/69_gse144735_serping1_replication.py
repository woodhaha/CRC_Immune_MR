#!/usr/bin/env python3
"""GSE144735（KULeuven CRC，6 患者 / 27,414 细胞）复现 GSE178341 的 SERPING1 细胞定位。

为什么做：本稿「SERPING1 以基质为主、肿瘤上皮极低」是 GRN 结论（STAT1 次级、
基质 TF 主导）的承重墙，而目前只有 GSE178341 一个图谱支撑。本脚本用**独立队列、
独立课题组**的数据复算同一口径：阳性 = ≥1 UMI（稀疏矩阵只存非零，缺失=0 不是缺失数据）。

本稿（GSE178341, 370,115 细胞）的对照值，来自 Results 已发表段落：
  fibroblasts 73–82% | macrophages 33–41% | endothelium 32–34% | tumour epithelium 2–3%
  overall 5.66%（20,947/370,115）
  患者内配对：肿瘤 5.22% vs 癌旁 3.07%（Wilcoxon P=0.0021，27/36 患者更高）

诚实性要求（本脚本刻意这样设计）：
 * 先按数据集**自己的** Cell_type / Cell_subtype 报，再单独给「我做的映射」表，
   两者分开，不混算 —— 映射是本脚本的判断，不是数据的属性。
 * 复现与不复现都要打印出来，并按区室给方向（本稿本身就是「4 层里 2 复现 / 1 相反 / 1 无」）。
 * 6 位患者 < 本稿 36 位，患者级配对检验力不足，脚本会明说 n 并给 Wilcoxon 但不夸大。

跑法：python -I 03_Analysis/scripts/69_gse144735_serping1_replication.py
"""
import gzip
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(r"F:\Researching\CRC_Immune_MR")
D = ROOT / "02_Data/GEO/GSE144735"
ANN = D / "GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz"
MTX = D / "GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz"
OUT_L = ROOT / "03_Analysis/logs/gse144735_serping1_replication.log"
OUT_T = ROOT / "03_Analysis/data/gse144735_serping1_positivity.tsv"
OUT_L.parent.mkdir(parents=True, exist_ok=True)

GENE = "SERPING1"

# 本稿 GSE178341 已发表的对照区间（Results 正文）
REF = {
    "fibroblasts": (73.0, 82.0),
    "macrophages": (33.0, 41.0),
    "endothelium": (32.0, 34.0),
    "tumour epithelium": (2.0, 3.0),
}
# 我做的映射：GSE144735 注释 -> 本稿四区室。这是判断，不是数据属性，单独成表。
MAP = {
    "Myofibroblasts": "fibroblasts",
    "Stromal 1": "fibroblasts",
    "Stromal 3": "fibroblasts",
    "Smooth muscle cells": "fibroblasts(support)",
    "Enteric glial cells": "fibroblasts(support)",
    "Tip-like ECs": "endothelium",
    "Stalk-like ECs": "endothelium",
    "Pro-inflammatory": "macrophages",
    "Anti-inflammatory": "macrophages",
    "SPP1+B": "macrophages",
}
MAP_COARSE = {"Epithelial cells": "tumour epithelium"}


def wilcoxon_signed_rank(diffs):
    """纯标准库 Wilcoxon 符号秩（双侧，正态近似，含并列校正）。n<10 时不给 p。"""
    d = [x for x in diffs if x != 0]
    n = len(d)
    if n < 10:
        return None, n
    order = sorted(range(n), key=lambda i: abs(d[i]))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(d[order[j + 1]]) == abs(d[order[i]]):
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    w_pos = sum(r for r, v in zip(ranks, d) if v > 0)
    w_neg = sum(r for r, v in zip(ranks, d) if v < 0)
    w = min(w_pos, w_neg)
    ties = defaultdict(int)
    for r in ranks:
        ties[r] += 1
    tie_term = sum(t ** 3 - t for t in ties.values())
    mu = n * (n + 1) / 4
    sd = math.sqrt(n * (n + 1) * (2 * n + 1) / 24 - tie_term / 48)
    if sd == 0:
        return None, n
    z = (w - mu) / sd
    p = 2 * statistics.NormalDist().cdf(-abs(z))
    return min(p, 1.0), n


def load_annotation():
    """cell -> (patient, class, cell_type, cell_subtype)"""
    ann = {}
    with gzip.open(ANN, "rt", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            ann[f[ix["Index"]]] = (f[ix["Patient"]], f[ix["Class"]],
                                   f[ix["Cell_type"]], f[ix["Cell_subtype"]])
    return ann


def find_gene_row(fh, ann_cells):
    """自动判方向：返回 (cells 顺序, SERPING1 每细胞计数) 或抛错。"""
    hdr = fh.readline().rstrip("\n").split("\t")
    first_is_index = hdr[0].strip() in ("", "Index", "index", "gene", "gene_id", "symbol", "Gene")
    cells = hdr[1:] if first_is_index else hdr
    cell_set = set(cells)
    n_known = len(cell_set & set(ann_cells))
    print(f"[matrix] 列数={len(hdr)}  首列='{hdr[0][:40]}'  与注释表细胞名交集={n_known:,}")
    if n_known == 0:
        # 反过来试：行为细胞
        print("[matrix] 列不是细胞 -> 假定为 cells×genes（转置）")
        transposed = True
        cells, transposed_cells = None, True
    else:
        transposed = False
    if transposed:
        raise SystemExit("未识别矩阵方向，先人工看两行 header 再改脚本")
    # genes × cells：流式找 SERPING1 行
    got = None
    n_rows = 0
    for line in fh:
        n_rows += 1
        if n_rows % 20000 == 0:
            print(f"   ... 扫到第 {n_rows:,} 行", file=sys.stderr)
        p = line.split("\t", 1)
        if len(p) < 2:
            continue
        sym = p[0].strip().strip('"')
        if sym.upper() == GENE:
            vals = p[1].rstrip("\n").split("\t")
            got = vals
            print(f"[matrix] 命中 {GENE} 于第 {n_rows:,} 行，值数={len(vals)}")
            break
    if got is None:
        raise SystemExit(f"!!! 矩阵里没有 {GENE}（可能用 Ensembl ID 或该基因未收录）—— 不可编造，须先确认基因标识体系")
    return cells, got


def main():
    if not MTX.exists():
        raise SystemExit(f"缺矩阵文件：{MTX}")
    ann = load_annotation()
    print(f"[annotation] {len(ann):,} 细胞，{len({v[0] for v in ann.values()})} 位患者")

    with gzip.open(MTX, "rt", errors="ignore") as fh:
        cells, row = find_gene_row(fh, ann)

    # 对齐细胞顺序
    pos, n_cells, n_missing = defaultdict(int), defaultdict(int), 0
    for c, v in zip(cells, row):
        a = ann.get(c)
        if a is None:
            n_missing += 1
            continue
        try:
            cnt = float(v)
        except ValueError:
            continue
        n_cells[a] += 1
        if cnt >= 1:
            pos[a] += 1
    print(f"[align] 注释匹配 {sum(n_cells.values()):,} 细胞；矩阵列未在注释表中 = {n_missing:,}")

    log = [f"GSE144735 (KULeuven CRC) SERPING1 阳性率复现 — 口径：≥1 UMI，与本稿 GSE178341 一致",
           f"细胞 {sum(n_cells.values()):,} / 患者 {len({v[0] for v in ann.values()})}"]

    def block(title, keyf):
        log.append(f"\n=== {title} ===")
        agg_n, agg_p = defaultdict(int), defaultdict(int)
        # n_cells / pos 以 (patient, class, cell_type, cell_subtype) 元组为键，
        # 必须迭代 ann.values()；迭代 ann 本身拿到的是细胞条码字符串（曾经踩过：
        # a[2] 取到条码第 3 个字符，打出 'L'/'U' 这种垃圾分组）
        for a in set(ann.values()):
            k = keyf(a)
            if k is None:
                continue
            agg_n[k] += n_cells.get(a, 0)
            agg_p[k] += pos.get(a, 0)
        rows = []
        for k in sorted(agg_n, key=lambda x: -(agg_p[x] / agg_n[x] if agg_n[x] else 0)):
            n, p = agg_n[k], agg_p[k]
            pct = 100 * p / n if n else float("nan")
            rows.append((k, n, p, pct))
            log.append(f"   {str(k):<40} n={n:>7,}  pos={p:>6,}  {pct:6.2f}%")
        return rows

    tot_n = sum(n_cells.values()); tot_p = sum(pos.values())
    log.append(f"\n总阳性率 = {tot_p:,}/{tot_n:,} = {100*tot_p/tot_n:.2f}%   （本稿 GSE178341 = 5.66%）")

    block("按数据集自己的 Cell_type（未做任何映射）", lambda a: a[2])
    sub_rows = block("按数据集自己的 Cell_subtype", lambda a: (a[2], a[3]))
    mapped = block("按【本脚本的映射】归到本稿四区室",
                   lambda a: MAP.get(a[3]) or MAP_COARSE.get(a[2]))
    block("按 Class（Tumor/Border/Normal）", lambda a: a[1])

    log.append("\n=== 与本稿 GSE178341 对照 ===")
    log.append(f"{'区室':<26}{'GSE178341 已发表':>20}{'GSE144735 本次':>16}{'判定':>10}")
    mp = {k: (n, p, pct) for k, n, p, pct in mapped}
    for comp, (lo, hi) in REF.items():
        hit = mp.get(comp)
        if not hit:
            log.append(f"{comp:<26}{f'{lo}–{hi}%':>20}{'无对应':>16}{'—':>10}")
            continue
        v = hit[2]
        verdict = "复现" if lo - 5 <= v <= hi + 5 else ("更高" if v > hi else "更低")
        log.append(f"{comp:<26}{f'{lo}–{hi}%':>20}{f'{v:.2f}%':>16}{verdict:>10}")

    # 患者内配对：Tumor vs Normal（只用这两类，Border 不入）
    log.append("\n=== 患者内配对 Tumor vs Normal（≥30 细胞/层的患者才计入，与本稿同阈值）===")
    per = defaultdict(lambda: [0, 0])   # (patient, class) -> [n, pos]
    for a, n in n_cells.items():
        if a[1] in ("Tumor", "Normal"):
            per[(a[0], a[1])][0] += n
            per[(a[0], a[1])][1] += pos.get(a, 0)
    pats = sorted({k[0] for k in per})
    diffs, used = [], []
    for pt in pats:
        t, no = per.get((pt, "Tumor")), per.get((pt, "Normal"))
        if not t or not no or t[0] < 30 or no[0] < 30:
            log.append(f"   {pt}: 细胞数不足（T={t[0] if t else 0}, N={no[0] if no else 0}）-> 剔除")
            continue
        ft, fn = 100 * t[1] / t[0], 100 * no[1] / no[0]
        diffs.append(ft - fn); used.append(pt)
        log.append(f"   {pt}: Tumor {ft:6.2f}% (n={t[0]:,})  vs  Normal {fn:6.2f}% (n={no[0]:,})  Δ={ft-fn:+.2f} pp")
    if used:
        p, n_eff = wilcoxon_signed_rank(diffs)
        hi = sum(1 for d in diffs if d > 0)
        log.append(f"   → n={len(used)} 位患者，肿瘤更高 {hi}/{len(used)}；"
                   f"中位 Δ={statistics.median(diffs):+.2f} pp；Wilcoxon P={('%.4g' % p) if p is not None else f'n<10 不给 p（n_eff={n_eff}）'}")
        log.append(f"   本稿对照：36 位患者，肿瘤 5.22% vs 癌旁 3.07%，中位 Δ=+1.65 pp，P=0.0021，27/36 更高")
        log.append("   ⚠️ 本队列仅 6 位患者，患者级配对检验力远低于本稿；细胞级阳性率对比才是主要证据。")

    # 附加：上皮 CMS 亚型（本稿 bulk MSI-H 富集的单细胞旁证）
    log.append("\n=== 附加：上皮 Cell_subtype 的 CMS 标签（旁证 MSI-H 富集，非主分析）===")
    cms = defaultdict(lambda: [0, 0])
    for a in set(ann.values()):
        if a[2] == "Epithelial cells" and a[3].startswith("CMS"):
            cms[a[3]][0] += n_cells.get(a, 0)
            cms[a[3]][1] += pos.get(a, 0)
    for k in sorted(cms):
        n, p = cms[k]
        log.append(f"   {k:<8} n={n:>6,}  pos={p:>5,}  {100*p/n if n else 0:6.2f}%")
    log.append("   注意：CMS 是上皮细胞的转录组分型，不等于肿瘤 MSI 状态；只有 CMS1 与 MSI-H 相关，")
    log.append("   且此处样本量小，只作方向性旁证，不可当复现。")

    OUT_T.write_text(
        "level\tkey\tn_cells\tn_positive\tpct_positive\n"
        + "\n".join(f"mapped\t{k}\t{n}\t{p}\t{pct:.4f}" for k, n, p, pct in mapped) + "\n"
        + "\n".join(f"subtype\t{k[0]}|{k[1]}\t{n}\t{p}\t{pct:.4f}" for k, n, p, pct in sub_rows) + "\n",
        encoding="utf-8")
    txt = "\n".join(log)
    print("\n" + txt)
    OUT_L.write_text(txt + "\n", encoding="utf-8")
    print(f"\n落盘：{OUT_L.name} / {OUT_T.name}")

    # 自检：Wilcoxon 对已知对称数据应给出不显著
    p_sym, _ = wilcoxon_signed_rank([1, -1, 2, -2, 3, -3, 1, -1, 2, -2, 0, 0])
    assert p_sym is None or p_sym > 0.5, f"wilcoxon broken on symmetric data: {p_sym}"
    p_str, _ = wilcoxon_signed_rank([2] * 12)
    assert p_str is not None and p_str < 0.001, f"wilcoxon broken on all-positive: {p_str}"
    print("[selfcheck] wilcoxon_signed_rank 对称不显著 / 全正显著 -> OK")


if __name__ == "__main__":
    main()
