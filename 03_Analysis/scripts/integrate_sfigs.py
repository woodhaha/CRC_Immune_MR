#!/usr/bin/env python3
"""Integrate supplementary figures S1-S3 into manuscript (citations + section)."""
M = "04_Manuscript"

# ---- text citations (identical in all files, LaTeX uses ~ instead of space) ----
md_edits = [
    ("(PP.H4 = 86.4%** under the default prior; Fig. 3)",
     "(PP.H4 = 86.4%** under the default prior; Fig. 3, S1)"),
    ("and stable leave-one-out results, confirming the single-instrument finding",
     "and stable leave-one-out results (Fig. S2), confirming the single-instrument finding"),
    ("a hub regulator of multiple plasma proteolytic cascades — complement, coagulation, the kallikrein-kinin system, and fibrinolysis [23]",
     "a hub regulator of multiple plasma proteolytic cascades — complement, coagulation, the kallikrein-kinin system, and fibrinolysis [23] (Fig. S3)"),
]
tex_edits = [
    ("(PP.H4 = 86.4\\%** under the default prior; Fig.~3)",
     "(PP.H4 = 86.4\\%** under the default prior; Fig.~3, S1)"),
    ("and stable leave-one-out results, confirming the single-instrument finding",
     "and stable leave-one-out results (Fig.~S2), confirming the single-instrument finding"),
    ("a hub regulator of multiple plasma proteolytic cascades --- complement, coagulation, the kallikrein-kinin system, and fibrinolysis \\cite{Defendi2025}",
     "a hub regulator of multiple plasma proteolytic cascades --- complement, coagulation, the kallikrein-kinin system, and fibrinolysis \\cite{Defendi2025} (Fig.~S3)"),
]

for f in ("Methods_Results.md", "Submission_IJC.md"):
    p = f"{M}/{f}"
    s = open(p, encoding="utf-8").read()
    for old, new in md_edits:
        if old in s:
            s = s.replace(old, new, 1)
    # add supplementary figures section before ## References
    sfig = "\n## Supplementary Figures\n\n" \
           "**Figure S1. Regional association at the SERPING1 (chr11) locus.** $-$log$_{10}$($P$) for the SERPING1 cis-pQTL (CKB) and CRC GWAS (BBJ) across the chr11 cis region. The lead pQTL is highlighted; the shared regional signal underlies the colocalization (PP.H4 = 86.4%).\n\n" \
           "**Figure S2. Multi-instrument sensitivity analysis for SERPING1.** Forest plot of three independent cis-pQTL instruments, the pooled IVW and weighted-median estimates, and leave-one-out IVW results. The effect is robust to instrument selection.\n\n" \
           "**Figure S3. SERPING1 as a hub of four plasma proteolytic cascades.** SERPING1 (C1-INH) regulates complement, coagulation, kallikrein-kinin, and fibrinolysis. Single-pathway hubs (F11, KLKB1, PLG, CPB2) show no MR signal, whereas the multi-pathway hub SERPING1 is causal.\n\n"
    if "## References" in s:
        s = s.replace("## References", sfig + "## References", 1)
    open(p, "w", encoding="utf-8").write(s)
    print(f"integrated sfigs into {f}")

# ---- .tex ----
p = f"{M}/Submission_IJC.tex"
s = open(p, encoding="utf-8").read()
for old, new in tex_edits:
    if old in s:
        s = s.replace(old, new, 1)
sfig = r"""\section*{Supplementary Figures}

\begin{figure}[htbp]
\centering
\includegraphics[width=\textwidth]{FigS1_SERPING1_locuszoom.pdf}
\caption{Regional association at the SERPING1 (chr11) locus. $-\log_{10}(P)$ for the SERPING1 cis-pQTL (CKB) and CRC GWAS (BBJ) across the chr11 cis region; the lead pQTL is highlighted.}
\label{fig:S1}
\end{figure}

\begin{figure}[htbp]
\centering
\includegraphics[width=\textwidth]{FigS2_multiv_sensitivity.pdf}
\caption{Multi-instrument sensitivity analysis for SERPING1. Forest plot of three independent cis-pQTL instruments, the pooled IVW and weighted-median estimates, and leave-one-out IVW results.}
\label{fig:S2}
\end{figure}

\begin{figure}[htbp]
\centering
\includegraphics[width=0.9\textwidth]{FigS3_fourpathway_hub.pdf}
\caption{SERPING1 as a hub of four plasma proteolytic cascades (complement, coagulation, kallikrein-kinin, fibrinolysis). Single-pathway hubs (F11, KLKB1, PLG, CPB2) show no MR signal, whereas the multi-pathway hub SERPING1 is causal.}
\label{fig:S3}
\end{figure}

"""
if r"\section*{References}" in s:
    s = s.replace(r"\section*{References}", sfig + r"\section*{References}", 1)
open(p, "w", encoding="utf-8").write(s)
print("integrated sfigs into Submission_IJC.tex")
