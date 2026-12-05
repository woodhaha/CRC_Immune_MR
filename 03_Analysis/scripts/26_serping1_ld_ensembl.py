#!/usr/bin/env python3
"""SERPING1 cis-pQTL 两两 LD (r², 1000G EAS) via Ensembl REST API。

零下载：位置->rsID (overlap API) -> LD (ld/human API)。
窗口 1.2Mb（覆盖 3 个已匹配 BBJ 的信号）。
"""
import json, time, urllib.request

POSITIONS = [57617046, 58190103, 57115890, 56555357, 58801316, 56006441]
POP = "1000GENOMES:phase_3:EAS"
WINDOW = 1200  # kb

def get(url):
    req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)

# 1) 位置 -> rsID
pos2rs = {}
for p in POSITIONS:
    try:
        d = get(f"https://rest.ensembl.org/overlap/region/human/11:{p}-{p}?feature=variation")
        if d:
            pos2rs[p] = d[0]["id"]
            print(f"  {p:,} -> {d[0]['id']}  ({'/'.join(d[0].get('alleles', []))})")
        else:
            print(f"  {p:,} -> 无变异")
    except Exception as e:
        print(f"  {p:,} -> ERROR {e}")
    time.sleep(0.3)

# 2) 每个 rsID 查 EAS LD，收集两两 r²
ld = {}  # (pos1, pos2) -> r2
for p, rs in pos2rs.items():
    try:
        url = f"https://rest.ensembl.org/ld/human/{rs}/{POP}?window_size={WINDOW}"
        d = get(url)
        for item in d:
            v2 = item["variation2"]
            # v2 对应某个位置？
            for p2, rs2 in pos2rs.items():
                if v2 == rs2 and p2 != p:
                    key = tuple(sorted((p, p2)))
                    ld[key] = item["r2"]
    except Exception as e:
        print(f"  LD query {rs}: ERROR {e}")
    time.sleep(0.3)

print("\n=== 两两 r² (1000G EAS) ===")
for p1 in sorted(pos2rs):
    for p2 in sorted(pos2rs):
        if p2 <= p1:
            continue
        key = tuple(sorted((p1, p2)))
        if key in ld:
            flag = "  <-- 距离聚类认为独立但 r²>0.1" if ld[key] > 0.1 else ""
            print(f"  {p1:,} vs {p2:,}  r²={ld[key]:.3f}{flag}")
        else:
            print(f"  {p1:,} vs {p2:,}  (LD 数据缺失)")

# 3) 正式聚类（r²<0.1 独立）
indep = []
for p in sorted(pos2rs, key=lambda x: x):  # 简化：按位置
    if not any(ld.get(tuple(sorted((p, s))), 0) > 0.1 for s in indep):
        indep.append(p)
print(f"\n=== r²<0.1 独立信号: {len(indep)} 个 ===")
for p in indep:
    print(f"  chr11:{p:,}")
