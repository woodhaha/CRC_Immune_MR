from pathlib import Path
#!/usr/bin/env python3
"""52 — targeted: SERPING1 rows in the mass-spec epitope tables.

ST1  = the 1,980 proteins the MS GWAS actually assayed (SERPING1 is present, so a
       reagent-immune verdict is available).
ST9  = 319 deCODE SomaScan cis-pQTLs evaluated against MS.
ST10 = 392 UKB-PPP Olink cis-pQTLs evaluated against MS.
ST12 = the 46 pQTLs reported on the SAME variant by both platforms.
MSPA > 0.8 abundance QTL ; MSPA < 0.2 epitope artifact.
Header row is located automatically (these sheets carry a title row first).
"""
import openpyxl

XLSX = str(Path(__file__).resolve().parents[2] / "02_Data/external/suhre2025_ms_pqtl/41588_2025_2413_MOESM10_ESM.xlsx")
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)

for name in ("ST1", "ST9", "ST10", "ST12"):
    ws = wb[name]
    rows = [[("" if c is None else str(c)) for c in r] for r in ws.iter_rows(values_only=True)]
    # header = first row with >=3 non-empty cells that no earlier data row contradicts
    hdr_i = next((i for i, r in enumerate(rows[:6])
                  if sum(1 for c in r if c.strip()) >= 3), 0)
    hdr = rows[hdr_i]
    print(f"\n===== {name} ===== (header row {hdr_i+1}, {len(rows)-hdr_i-1} data rows)")
    print("  cols:", [c for c in hdr if c.strip()][:24])
    hits = [(i, r) for i, r in enumerate(rows[hdr_i + 1:], hdr_i + 2)
            if any(k in " ".join(r).upper() for k in ("SERPING1", "RS4926", "RS34052104", "RS10896632"))]
    if not hits:
        print("  no SERPING1 / rs4926 row")
        continue
    for i, r in hits[:8]:
        pairs = [f"{h}={v}" for h, v in zip(hdr, r) if v.strip() and h.strip()]
        bare = [v for h, v in zip(hdr, r) if v.strip() and not h.strip()]
        print(f"  r{i}: " + " | ".join(pairs[:22]))
        if bare:
            print(f"        (unnamed) " + " | ".join(bare[:26]))
wb.close()
