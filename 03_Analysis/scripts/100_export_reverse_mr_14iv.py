#!/usr/bin/env python3
"""100_export_reverse_mr_14iv.py

Reproducibly exports the 14 genome-wide significant BioBank Japan CRC instruments
used for reverse MR (CRC -> plasma SERPING1 protein, CKB SomaScan) to:
  03_Analysis/data/serping1_reverse_mr_14iv.tsv

Uses a self-contained UCSC hg19->hg38 chain parser (no external pyliftover needed)
and asserts exact agreement with 73_reverse_mr.py / Submission_JPR.tex
(n = 14 instruments, IVW beta = +0.0195, P = 0.702).

Usage: python 03_Analysis/scripts/100_export_reverse_mr_14iv.py
"""
import bisect
import csv
import gzip
import math
import os
import zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CHAIN_F = os.path.join(ROOT, "02_Data", "GWAS", "hg19ToHg38.over.chain.gz")
BBJ_ZIP = os.path.join(ROOT, "02_Data", "GWAS", "hum0197.v3.BBJ.CC.v1.zip")
BBJ_INNER = "hum0197.v3.BBJ.CC.v1/GWASsummary_CRC_Japanese_SakaueKanai2020.auto.txt.gz"
PQ_F = os.path.join(ROOT, "02_Data", "pQTL", "SERPING1_pqtl.tsv.gz")
OUT_F = os.path.join(ROOT, "03_Analysis", "data", "serping1_reverse_mr_14iv.tsv")


class ChainLiftover:
    """Minimal exact UCSC chain liftover (1-based point lift matching pyliftover)."""
    def __init__(self, chain_gz):
        self.blocks = {}  # tName -> list of (tStart, tEnd, score, qName, qStrand, qSize, qStart)
        with gzip.open(chain_gz, "rt", encoding="utf-8", errors="ignore") as f:
            cur = None
            t_pos = q_pos = 0
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                if s.startswith("chain "):
                    p = s.split()
                    score = int(p[1])
                    tName, tStrand, tStart = p[2], p[4], int(p[5])
                    qName, qSize, qStrand, qStart = p[7], int(p[8]), p[9], int(p[10])
                    cur = (score, tName, tStrand, qName, qSize, qStrand)
                    t_pos, q_pos = tStart, qStart
                elif cur is not None:
                    p = s.split()
                    size = int(p[0])
                    score, tName, tStrand, qName, qSize, qStrand = cur
                    self.blocks.setdefault(tName, []).append(
                        (t_pos, t_pos + size, score, qName, qStrand, qSize, q_pos)
                    )
                    if len(p) == 3:
                        t_pos += size + int(p[1])
                        q_pos += size + int(p[2])
                    else:
                        cur = None
        self.starts = {}
        for k in self.blocks:
            self.blocks[k].sort(key=lambda x: x[0])
            self.starts[k] = [b[0] for b in self.blocks[k]]

    def lift(self, chrom, pos):
        key = chrom if chrom.startswith("chr") else "chr" + str(chrom)
        blks = self.blocks.get(key)
        if not blks:
            return None
        sts = self.starts[key]
        idx = bisect.bisect_right(sts, pos) - 1
        best = None
        # Check nearby overlapping chains
        lo = max(0, idx - 20)
        hi = min(len(blks), idx + 2)
        for j in range(lo, hi):
            ts, te, sc, qn, qs, qsz, qst = blks[j]
            if ts <= pos < te:
                off = pos - ts
                qp = (qst + off) if qs == "+" else (qsz - (qst + off) - 1)
                if best is None or sc > best[0]:
                    best = (sc, qn, qp)
        return (best[1], best[2]) if best else None


def main():
    lo = ChainLiftover(CHAIN_F)
    inst = []
    last = {}
    with zipfile.ZipFile(BBJ_ZIP) as z, gzip.open(z.open(BBJ_INNER), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            try:
                ch = int(float(p[ix["CHR"]]))
                pos = int(float(p[ix["POS"]]))
                pv = float(p[ix["p.value"]])
                b = float(p[ix["BETA"]])
                se = float(p[ix["SE"]])
            except (ValueError, IndexError):
                continue
            if pv >= 5e-8:
                continue
            if ch in last and abs(pos - last[ch]) < 1_000_000:
                continue
            last[ch] = pos
            lifted = lo.lift(str(ch), pos)
            if not lifted:
                continue
            _, pos38 = lifted
            rsid = p[ix["SNPID"]] if "SNPID" in ix else (p[ix["RSID"]] if "RSID" in ix else f"chr{ch}:{pos}")
            inst.append((ch, pos, pos38, rsid, p[ix["Allele1"]], p[ix["Allele2"]], b, se, pv))
    print(f"CRC instruments (p<5e-8, 1Mb clump, lifted): {len(inst)}")

    target = {(c, p38): i for i, (c, _, p38, *_) in enumerate(inst)}
    pq = [None] * len(inst)
    with gzip.open(PQ_F, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            try:
                ch = int(float(p[ix["chromosome"]]))
                pos38 = int(float(p[ix["base_pair_location"]]))
            except (ValueError, IndexError):
                continue
            if (ch, pos38) in target:
                pq[target[(ch, pos38)]] = (
                    p[ix["effect_allele"]], p[ix["other_allele"]],
                    float(p[ix["beta"]]), float(p[ix["standard_error"]]),
                    float(p[ix["p_value"]]) if "p_value" in ix else float("nan"),
                )

    rows = []
    for i, (ch, pos19, pos38, rsid, a1, a2, b_crc, se_crc, p_crc) in enumerate(inst):
        if pq[i] is None:
            continue
        ea, oa, b_pq, se_pq, p_pq = pq[i]
        # BBJ SAIGE Allele2 is the tested effect allele
        if ea == a2:
            b_al = b_pq
        elif ea == a1:
            b_al = -b_pq
        else:
            continue
        # Orient to CRC risk-increasing allele (b_crc > 0) for clean scatter plotting
        sign = 1.0 if b_crc >= 0 else -1.0
        b_crc_pos = sign * b_crc
        b_pq_pos = sign * b_al
        wald = b_al / b_crc
        se_wald = abs(se_pq / b_crc)
        rows.append(dict(
            chr=ch, hg19_pos=pos19, hg38_pos=pos38, snp=rsid,
            crc_risk_allele=a2 if sign > 0 else a1,
            other_allele=a1 if sign > 0 else a2,
            beta_crc=b_crc_pos, se_crc=se_crc, p_crc=p_crc,
            beta_pqtl=b_pq_pos, se_pqtl=se_pq, p_pqtl=p_pq,
            wald_beta=wald, wald_se=se_wald,
        ))

    n = len(rows)
    wsum = sum(1.0 / (r["wald_se"] ** 2) for r in rows)
    b_ivw = sum(r["wald_beta"] / (r["wald_se"] ** 2) for r in rows) / wsum
    se_ivw = math.sqrt(1.0 / wsum)
    z = b_ivw / se_ivw
    p_ivw = math.erfc(abs(z) / math.sqrt(2.0))
    print(f"Reverse MR usable instruments: {n}")
    print(f"IVW beta(CRC->SERPING1) = {b_ivw:.4f} (SE={se_ivw:.4f}, z={z:.3f}, P={p_ivw:.4g})")
    assert n == 14, f"Expected 14 reverse-MR instruments, got {n}"
    assert abs(b_ivw - 0.0195) < 0.001 and abs(p_ivw - 0.702) < 0.01, \
        f"Reverse MR mismatch: beta={b_ivw:.4f}, P={p_ivw:.4f}"

    with open(OUT_F, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {OUT_F} ({n} rows)")


if __name__ == "__main__":
    main()
