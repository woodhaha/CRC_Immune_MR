#!/usr/bin/env python3
"""GRNBoost2 核心（sklearn 实现，绕开 Windows Dask 坑）：对 SERPING1 回归全部 TF，看 STAT1/STAT3 重要性排名。"""
import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingRegressor

EXPR = "03_Analysis/data/pyscenic_expr.csv"
TF_FILE = "03_Analysis/data/pyscenic_tf.txt"
TARGETS = ["SERPING1", "C1S", "C3", "CXCL10", "GBP1"]  # SERPING1 + 对照 ISG

expr = pd.read_csv(EXPR, index_col=0)
tf = [l.strip() for l in open(TF_FILE) if l.strip()]
tf_avail = [t for t in tf if t in expr.index]
print("expr:", expr.shape, "| TFs:", len(tf_avail))

X = expr.loc[tf_avail].T.values  # cells × TFs

results = {}
for tgt in TARGETS:
    if tgt not in expr.index:
        print(f"\n{tgt}: not in matrix, skip")
        continue
    y = expr.loc[tgt].values
    reg = GradientBoostingRegressor(n_estimators=100, max_depth=3, random_state=0)
    reg.fit(X, y)
    imp = reg.feature_importances_
    ranking = sorted(zip(tf_avail, imp), key=lambda x: -x[1])
    results[tgt] = ranking
    print(f"\n=== TF→{tgt}  top 12 (of {len(ranking)}) ===")
    for r, (g, v) in enumerate(ranking[:12], 1):
        print(f"  {r:2d}. {g:12s} {v:.4f}")
    for stat in ("STAT1", "STAT3"):
        rk = [g for g, v in ranking].index(stat) + 1
        vi = dict(ranking)[stat]
        print(f"  → {stat}: rank {rk}/{len(ranking)}, importance {vi:.4f}")

# 保存
out = []
for tgt, ranking in results.items():
    for g, v in ranking:
        out.append((tgt, g, v))
pd.DataFrame(out, columns=["target", "TF", "importance"]).to_csv(
    "03_Analysis/data/grnboost2_serping1_adj.tsv", sep="\t", index=False)
print("\nsaved grnboost2_serping1_adj.tsv")
