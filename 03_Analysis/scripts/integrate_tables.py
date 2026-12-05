#!/usr/bin/env python3
"""Insert Table 2 (data sources) + Table 3 (complement cascade) into manuscript files."""
import re

M = "04_Manuscript"

# ---- read generated Table 2 + Table 3 (markdown) ----
gen = open(f"{M}/_main_tables_generated.md", encoding="utf-8").read()
# split into Table 2 and Table 3
table2_md = gen.split("## Table 2.")[1].split("---")[0].strip()
table3_md = gen.split("## Table 3.")[1].strip()

# fix Bonferroni notation (e-03 -> ×10⁻³)
table3_md = table3_md.replace("2.08e-03", "2.08×10⁻³").replace("2.17e-03", "2.17×10⁻³")

# ---- insert into .md files ----
anchor_md = "| MSI-H complement upregulation | 17/36 genes (SERPING1 8th) | — | cascade-wide |\n\n---"
insert_md = ("| MSI-H complement upregulation | 17/36 genes (SERPING1 8th) | — | cascade-wide |\n\n"
             "**Table 2. Data sources and study cohorts**\n\n" + table2_md + "\n\n"
             "**Table 3. Complement cascade-wide Mendelian randomization**\n\n" + table3_md + "\n\n---")

for f in ("Methods_Results.md", "Submission_IJC.md"):
    p = f"{M}/{f}"
    s = open(p, encoding="utf-8").read()
    assert anchor_md in s, f"anchor not found in {f}"
    s = s.replace(anchor_md, insert_md)
    open(p, "w", encoding="utf-8").write(s)
    print(f"inserted Table 2/3 into {f}")

# ---- add text citations ----
# Table 2 -> Methods study design; Table 3 -> Results cascade section
for f in ("Methods_Results.md", "Submission_IJC.md"):
    p = f"{M}/{f}"
    s = open(p, encoding="utf-8").read()
    s = s.replace("followed by clinical validation in TCGA (Fig. 1).",
                  "followed by clinical validation in TCGA (Fig. 1; Table 2).", 1)
    s = s.replace("whereas expression activation is cascade-wide in the immune-rich MSI-H subtype (Fig. 10).",
                  "whereas expression activation is cascade-wide in the immune-rich MSI-H subtype (Fig. 10; Table 3).", 1)
    open(p, "w", encoding="utf-8").write(s)
    print(f"added citations in {f}")
