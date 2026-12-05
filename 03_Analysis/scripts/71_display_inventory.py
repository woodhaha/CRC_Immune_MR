#!/usr/bin/env python3
"""展示项台账：数清正文/补充到底有多少、引用是否闭合、尺寸是否合规。

存在理由：本轮我三次因为「统计口径/正则写错」得出错误结论（图注高度按 21 词/行低估、
双反斜杠导致 \\begin{figure} 计数为 0、文件名含数字使 SI 源图只匹配到 5 个）。
把一个可复算的统计固化成脚本，比每次现写正则可靠。

跑法：python 03_Analysis/scripts/71_display_inventory.py
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TEX = ROOT / "04_Manuscript/Submission_IJC.tex"
SF = ROOT / "04_Manuscript/Supplementary_Figures.md"
ST = ROOT / "04_Manuscript/Supplementary_Tables.md"
LOG = ROOT / "04_Manuscript/Submission_IJC.log"

# 源图 PDF 的真实尺寸（pt -> mm），供印刷字号核算
PT2MM = 25.4 / 72.0


def dims(pdf: Path):
    if not pdf.exists():
        return None
    m = re.search(rb"/MediaBox\s*\[([\d.\s]+)\]", pdf.read_bytes())
    if not m:
        return None
    x = [float(v) for v in m.group(1).split()]
    return ((x[2] - x[0]) * PT2MM, (x[3] - x[1]) * PT2MM)


def main():
    t = TEX.read_text(encoding="utf8")
    figs = re.findall(r"\\begin\{figure\}(.*?)\\end\{figure\}", t, re.S)
    tabs = re.findall(r"\\begin\{table\}(.*?)\\end\{table\}", t, re.S)
    bibs = re.findall(r"\\bibitem\{([^}]+)\}", t)
    cited = []
    for grp in re.findall(r"\\cite\{([^}]*)\}", t.split(r"\begin{thebibliography}")[0]):
        cited += [k.strip() for k in grp.split(",") if k.strip()]

    print("=" * 74)
    print("正文展示项")
    print("=" * 74)
    print(f"  主图 {len(figs)}   主表 {len(tabs)}   合计 {len(figs) + len(tabs)}")
    print(f"  引用 {len(set(cited))} 条唯一 / bibitem {len(bibs)} 条")
    print(f"  未被引用的 bibitem: {sorted(set(bibs) - set(cited)) or '无'}")
    print(f"  引用了但无 bibitem: {sorted(set(cited) - set(bibs)) or '无'}")

    print("\n主图构成与排版核算（article.cls + a4paper, margin=2.2cm）")
    TW, TH = 210 - 44, 297 - 44 - 16          # textwidth / 近似 textheight
    print(f"  textwidth = {TW:.0f}mm   textheight ≈ {TH:.0f}mm")
    print(f"  {'label':<20}{'源图':<34}{'宽':>7}{'高':>7}{'缩放':>7}{'8pt实印':>9}{'图注词':>7}{'合计mm':>8}")
    worst_font, over = 99.0, []
    for b in figs:
        lab = (re.search(r"\\label\{([^}]+)\}", b) or [None, "?"])[1]
        for opt, fn in re.findall(r"\\includegraphics\[([^\]]*)\]\{([^}]+)\}", b):
            mw = re.search(r"width=([\d.]+)\\textwidth", opt)
            mt = re.search(r"totalheight=([\d.]+)\\textheight", opt)
            f = float(mw.group(1)) if mw else 1.0
            hcap = float(mt.group(1)) * TH if mt else None
            d = dims(ROOT / "03_Analysis/figures" / fn)
            if not d:
                print(f"  {lab:<20}{fn:<34} (源文件缺失)")
                continue
            w, h = d
            # keepaspectratio 下 width 与 totalheight 谁紧谁生效；
            # 只按 width 推高度会高估图像块（本轮就因此误报过 4 张图超版心）
            scale = f * TW / w
            if hcap is not None and h * scale > hcap:
                scale = hcap / h
            ph = h * scale
            capw = len(re.sub(r"\s+", " ", (re.search(r"\\caption\{(.*?)\}(?:\s*\\label|\s*$)", b, re.S) or ["", ""])[1]).split())
            capph = capw / 10.0 * 4.6          # 166mm 宽实测约 10 词/行
            tot = ph + capph + 8
            font = 8 * scale
            worst_font = min(worst_font, font)
            flag = " ⚠" if tot > TH else ""
            if tot > TH:
                over.append(lab)
            print(f"  {lab:<20}{fn:<34}{w:>7.1f}{h:>7.1f}{scale:>7.3f}{font:>9.2f}{capw:>7}{tot:>8.0f}{flag}")
    print(f"\n  最小实印字号 = {worst_font:.2f} pt（Springer 硬下限 5pt；此列为等比缩放推算，可信）")
    print(f"  启发式判定偏高的图: {over or '无'}")
    print("  ⚠ '偏高' 是**预筛**不是结论：图注高度按 ~10 词/行、4.6mm/行估算，实测 LaTeX 排版更紧凑")
    print("    （本稿启发式报 3 张，编译器实测 Float too large = 0）。**以编译日志为准**，")
    print("    此列只用于提示哪几张图被图注挤占得最厉害，作为精简图注的优先级。")

    log = LOG.read_text(encoding="utf8", errors="ignore") if LOG.exists() else ""
    print(f"\n  编译日志 Float too large = {len(re.findall('Float too large', log))}"
          f" | Undefined = {len(re.findall('(Citation|Reference).*?undefined', log))}")

    sfd = SF.read_text(encoding="utf8")
    sf_titles = re.findall(r"^## Figure (S\d+)\.\s*(.+)$", sfd, re.M)
    sf_imgs = re.findall(r"figures/([A-Za-z0-9_]+)\.png", sfd)
    stt = ST.read_text(encoding="utf8")
    st_titles = re.findall(r"^## Table (S\d+)", stt, re.M) or re.findall(r"(Table S\d+)", stt)
    print("\n" + "=" * 74)
    print("补充材料")
    print("=" * 74)
    print(f"  附图 {len(sf_titles)} 张 / 引用图片文件 {len(sf_imgs)} 个")
    for (sid, ti), img in zip(sf_titles, sf_imgs):
        print(f"    {sid}: {ti[:58]:<60} <- {img}")
    print(f"  附表节标题匹配: {len(st_titles)}  (S1-S9 预期 9)")
    uncited = [s for s, _ in sf_titles if f"~{s}" not in t and f"{s}" not in t]
    print(f"  正文未提及的附图: {uncited or '无'}")


if __name__ == "__main__":
    main()
