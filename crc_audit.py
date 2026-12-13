#!/usr/bin/env python3
"""CRC_Immune_MR 一键投稿审计：机械一致性(config tripwires) + LaTeX 专项(引用/图/字数)。
用法：python crc_audit.py      退出码 1 = 有问题，逐条读 FAIL。
引用真实性另跑：python 04_Manuscript\\run_ref_exhaustive.py
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SKILL = Path(r"C:\Users\woodh\.agents\sub-modules\global\paper-audit")
cmds = [(sys.executable, [str(SKILL / "audit_consistency.py"), str(ROOT / "audit_config.json")], ROOT),
        (sys.executable, [str(SKILL / "check_tex.py")], ROOT / "04_Manuscript")]
bad = 0
for exe, args, cwd in cmds:
    print(f"\n######## {Path(args[0]).name} ########")
    bad += subprocess.call([exe] + args, cwd=str(cwd))
print("\n" + ("AUDIT FAILED" if bad else "AUDIT PASSED"))
sys.exit(1 if bad else 0)
