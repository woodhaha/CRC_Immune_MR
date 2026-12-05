#!/usr/bin/env python3
"""Audit: verify all 17 manuscript references against Crossref.

For each DOI, print the authoritative Crossref record (title, journal,
volume, issue, pages/article-number, year) so it can be compared against the
manuscript's claim. Does NOT modify anything.
"""
import json, sys, urllib.request, urllib.parse

REFS = [
    # (num, claim_journal, claim_year, doi_or_query)
    (1,  "Science Bulletin (preprint medRxiv)", "2026", "10.1101/2026.02.05.26345625"),
    (2,  "Nat Genet", "2021", "10.1038/s41588-021-00913-z"),
    (3,  "Nat Genet", "2021", "10.1038/s41588-021-00931-x"),
    (4,  "Nat Commun", "2025", "10.1038/s41467-025-67238-x"),
    (5,  "PLoS Genet", "2014", "10.1371/journal.pgen.1004383"),
    (6,  "PNAS", "2005", "10.1073/pnas.0506580102"),
    (7,  "Br J Cancer", "1989", "10.1038/bjc.1989.319"),
    (8,  "Molecules", "2020", "10.3390/molecules25030619"),
    (9,  "Clin Proteomics", "2025", "10.1186/s12014-025-09545-5"),
    (10, "J Transl Med", "2023", "10.1186/s12967-023-04525-5"),
    (11, "Int J Biol Macromol", "2026", "10.1016/j.ijbiomac.2026.150144"),
    (12, "SSRN preprint", "2026", "10.2139/ssrn.6362512"),
    (13, "Semin Immunol", "2025", "10.1016/j.smim.2024.101921"),
    (14, "Nucleic Acids Res", "2025", "10.1093/nar/gkaf1058"),
    (15, "Nat Rev Nephrol", "2023", "10.1038/s41581-023-00704-1"),
    (16, "Clin Transl Med", "2025", "10.1002/ctm2.70489"),
    (17, "Nature", "2023", "10.1038/s41586-022-05688-9"),
]

def get(doi):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    req = urllib.request.Request(url, headers={"User-Agent": "ref-audit/1.0 (mailto:zhouzhuha@wmu.edu.cn)"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)["message"]

for num, cj, cy, doi in REFS:
    try:
        m = get(doi)
        title = (m.get("title") or ["?"])[0][:90]
        jr = (m.get("container-title") or ["?"])[0]
        vol = m.get("volume", "-")
        iss = m.get("issue", "-")
        page = m.get("page", m.get("article-number", "-"))
        yr = m.get("issued", {}).get("date-parts", [[None]])[0][0]
        auth = m.get("author", [])
        n_auth = len(auth)
        first = auth[0].get("family", "?") if auth else "?"
        print(f"[{num:2d}] DOI {doi}")
        print(f"     CLAIM: {cj} ({cy})")
        print(f"     REAL : {jr} | vol {vol} iss {iss} p {page} | {yr} | {n_auth} auth, 1st={first}")
        print(f"     title: {title}")
    except Exception as e:
        print(f"[{num:2d}] DOI {doi}  -> ERROR: {type(e).__name__}: {e}")
    print()
