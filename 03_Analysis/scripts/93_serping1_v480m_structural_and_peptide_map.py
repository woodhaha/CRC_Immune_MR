#!/usr/bin/env python3
"""93_serping1_v480m_structural_and_peptide_map.py

Comparative Structural Proteomics of SERPING1 V480M (mature Val458, precursor Val480)
comparing Wild-Type Active Human C1-INH (RCSB PDB 5DU3, Val458, 2.1 A, C-terminal
serpin domain precursor residues 119-500) vs Natural Polymorphic Latent Human C1-INH
(RCSB PDB 2OAY, Met458, 2.35 A).

Key structural distinctions enforced:
  - Mature Phe455-Asp461 (precursor 477-483, containing Val458/Val480) is strand s4B
    of beta-sheet B (NOT strand s1C).
  - True strand s1C is mature Leu447-Glu450 (precursor 469-472), which peels out of
    beta-sheet C during active-to-latent RCL insertion (max shift 34.25 A across Leu447-Glu450).
  - Separates inter-strand beta-sheet B main-chain H-bonds (Val334 O-Val458 N 2.73 A)
    from strict side-chain hydrophobic packing contacts (Val458 CB/CG1/CG2 <= 5.0 A).
  - Computes reproducible Shrake-Rupley SASA (1.4 A probe, Bondi radii, Tien 2013
    Val MaxASA = 165.0 A^2).

Outputs:
  03_Analysis/data/serping1_v480m_structural_contacts.tsv
  03_Analysis/data/serping1_5du3_vs_2oay_ca_coords.tsv
  03_Analysis/data/serping1_v480m_structure_summary.json
"""
import csv
import json
import math
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "03_Analysis" / "data"
PDB_DIR = DATA / "_pdb_cache"
PDB_DIR.mkdir(exist_ok=True)

BACKBONE_ATOMS = {"N", "CA", "C", "O"}
VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
TIEN_MAX_ASA_VAL = 165.0  # Tien et al., PLoS ONE 2013 theoretical MaxASA for Val (A^2)


def fetch_pdb(pdb_id):
    p = PDB_DIR / f"{pdb_id.upper()}.pdb"
    if not p.exists():
        url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            p.write_bytes(resp.read())
    return p


def parse_pdb_chain(path, target_chain="A"):
    residues = {}
    chains_seen = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        ch = line[21].strip()
        if ch not in chains_seen:
            chains_seen.append(ch)
        if ch != target_chain:
            continue
        atom_name = line[12:16].strip()
        if atom_name.startswith("H"):
            continue
        resname = line[17:20].strip()
        resseq = int(line[22:26].strip())
        if line[26].strip():
            continue
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
        elem = (line[76:78].strip() or atom_name[0]).upper()
        if resseq not in residues:
            residues[resseq] = {"resname": resname, "ca": None, "atoms": []}
        residues[resseq]["atoms"].append((atom_name, elem, xyz))
        if atom_name == "CA":
            residues[resseq]["ca"] = xyz
    return residues, chains_seen


def shrake_rupley_residue_sasa(residues, target_resseq, probe=1.4, n_points=960):
    """Exact Shrake-Rupley SASA (golden-spiral Fibonacci sphere) for target residue."""
    idx = np.arange(n_points, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_points)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    sphere = np.column_stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)])

    # Collect all heavy atoms in chain
    all_xyz = []
    all_r = []
    all_key = []
    for rs, info in residues.items():
        for an, el, xyz in info["atoms"]:
            all_xyz.append(xyz)
            all_r.append(VDW_RADII.get(el, 1.70) + probe)
            all_key.append((rs, an))
    all_xyz = np.asarray(all_xyz)
    all_r = np.asarray(all_r)

    total_sasa = 0.0
    for i, (rs, an) in enumerate(all_key):
        if rs != target_resseq:
            continue
        c = all_xyz[i]
        ri = all_r[i]
        dists = np.linalg.norm(all_xyz - c, axis=1)
        nbr = np.where((dists > 1e-6) & (dists < (ri + all_r)))[0]
        pts = c + ri * sphere
        if len(nbr) == 0:
            acc = n_points
        else:
            d2 = np.sum((pts[:, None, :] - all_xyz[nbr][None, :, :]) ** 2, axis=2)
            exposed = np.all(d2 >= (all_r[nbr][None, :] ** 2), axis=1)
            acc = int(exposed.sum())
        total_sasa += 4.0 * math.pi * (ri ** 2) * (acc / n_points)
    return total_sasa


def kabsch_rmsd(P, Q):
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Qc.T @ Pc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    Q_aligned = Qc @ R.T + P.mean(axis=0)
    diff = np.linalg.norm(P - Q_aligned, axis=1)
    rmsd = float(math.sqrt(np.mean(diff ** 2)))
    return Q_aligned, diff, rmsd


def main():
    p_5du3 = fetch_pdb("5DU3")
    p_2oay = fetch_pdb("2OAY")
    r5, _ = parse_pdb_chain(p_5du3, "A")
    r2, _ = parse_pdb_chain(p_2oay, "A")

    val_res = 458  # precursor Val480
    arg_res = 444  # precursor P1 Arg466

    # Reproducible Shrake-Rupley SASA for Val458 in 5DU3
    sasa_val = shrake_rupley_residue_sasa(r5, val_res, probe=1.4, n_points=960)
    rasa_val = 100.0 * sasa_val / TIEN_MAX_ASA_VAL

    # Separate all-atom vs side-chain-only contacts around Val458
    v_all = r5[val_res]["atoms"]
    v_sc = [(an, el, xyz) for an, el, xyz in v_all if an not in BACKBONE_ATOMS]

    contacts = []
    for resseq, info in sorted(r5.items()):
        if resseq == val_res:
            continue
        best_all = min(
            ((float(np.linalg.norm(x1 - x2)), a1, a2) for a1, _, x1 in v_all for a2, _, x2 in info["atoms"]),
            key=lambda t: t[0],
        )
        best_sc = min(
            ((float(np.linalg.norm(x1 - x2)), a1, a2) for a1, _, x1 in v_sc for a2, _, x2 in info["atoms"]),
            key=lambda t: t[0],
        )
        if best_all[0] <= 5.0:
            ca_d = float(np.linalg.norm(r5[val_res]["ca"] - info["ca"])) if (r5[val_res]["ca"] is not None and info["ca"] is not None) else float("nan")
            is_bb_hbond = int(best_all[1] in BACKBONE_ATOMS and best_all[2] in BACKBONE_ATOMS and best_all[0] <= 3.5)
            contacts.append({
                "mature_resseq": resseq,
                "precursor_resseq": resseq + 22,
                "resname": info["resname"],
                "min_heavy_atom_dist_A": round(best_all[0], 2),
                "closest_pair": f"{best_all[1]}-{best_all[2]}",
                "min_sidechain_dist_A": round(best_sc[0], 2),
                "sidechain_pair": f"{best_sc[1]}-{best_sc[2]}",
                "sidechain_le_5A": int(best_sc[0] <= 5.0),
                "is_bb_hbond": is_bb_hbond,
                "ca_dist_A": round(ca_d, 2),
                "is_seq_neighbor": int(abs(resseq - val_res) <= 1),
            })

    out_c = DATA / "serping1_v480m_structural_contacts.tsv"
    with open(out_c, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(contacts[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(contacts)

    non_seq = [c for c in contacts if not c["is_seq_neighbor"]]
    sc_non_seq = [c for c in non_seq if c["sidechain_le_5A"] == 1]

    # Superimpose active 5DU3 vs latent 2OAY on common core CA atoms (excluding RCL 428-454)
    common = sorted(k for k in (set(r5.keys()) & set(r2.keys())) if r5[k]["ca"] is not None and r2[k]["ca"] is not None)
    P = np.array([r5[k]["ca"] for k in common])
    Q = np.array([r2[k]["ca"] for k in common])
    core_idx = [i for i, k in enumerate(common) if not (428 <= k <= 454)]
    _, _, core_rmsd = kabsch_rmsd(P[core_idx], Q[core_idx])

    Pc = P[core_idx] - P[core_idx].mean(axis=0)
    Qc = Q[core_idx] - Q[core_idx].mean(axis=0)
    U, S, Vt = np.linalg.svd(Qc.T @ Pc)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    Q_all_aligned = (Q - Q[core_idx].mean(axis=0)) @ R.T + P[core_idx].mean(axis=0)
    per_res_shift = {k: float(np.linalg.norm(P[i] - Q_all_aligned[i])) for i, k in enumerate(common)}

    s4b_shifts = [per_res_shift[k] for k in range(455, 462) if k in per_res_shift]
    s1c_shifts = [per_res_shift[k] for k in range(447, 451) if k in per_res_shift]
    s5b_shifts = [per_res_shift[k] for k in range(466, 474) if k in per_res_shift]
    ctail_shifts = [per_res_shift[k] for k in range(474, 477) if k in per_res_shift]
    rcl_shifts = [per_res_shift[k] for k in range(432, 450) if k in per_res_shift]

    ca_rows = []
    for i, k in enumerate(common):
        ca_rows.append({
            "mature_resseq": k,
            "precursor_resseq": k + 22,
            "resname": r5[k]["resname"],
            "x_5du3": round(float(P[i, 0]), 3),
            "y_5du3": round(float(P[i, 1]), 3),
            "z_5du3": round(float(P[i, 2]), 3),
            "x_2oay_aln": round(float(Q_all_aligned[i, 0]), 3),
            "y_2oay_aln": round(float(Q_all_aligned[i, 1]), 3),
            "z_2oay_aln": round(float(Q_all_aligned[i, 2]), 3),
            "ca_shift_5du3_vs_2oay_A": round(per_res_shift[k], 3),
            "dist_to_val458_A": round(float(np.linalg.norm(P[i] - r5[val_res]["ca"])), 3),
        })
    with open(DATA / "serping1_5du3_vs_2oay_ca_coords.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ca_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ca_rows)

    summary = {
        "pdb_active": "5DU3 (WT Val458, precursor Val480, serpin domain precursor 119-500)",
        "pdb_latent": "2OAY (natural polymorphic Met458, precursor Met480, latent state)",
        "common_ca_residues": len(common),
        "common_mature_range": f"{min(common)}-{max(common)} (precursor {min(common)+22}-{max(common)+22})",
        "serpin_core_rmsd_A": round(core_rmsd, 2),
        "val458_sasa_A2": round(sasa_val, 2),
        "val458_rasa_pct": round(rasa_val, 2),
        "val458_to_arg444_active_5du3_A": round(float(np.linalg.norm(r5[val_res]["ca"] - r5[arg_res]["ca"])), 2),
        "val458_to_arg444_latent_2oay_A": round(float(np.linalg.norm(r2[val_res]["ca"] - r2[arg_res]["ca"])), 2),
        "val458_ca_shift_active_vs_latent_A": round(per_res_shift[val_res], 2),
        "arg444_ca_shift_active_vs_latent_A": round(per_res_shift[arg_res], 2),
        "strand_s4B_455_461_mean_max_shift_A": [round(float(np.mean(s4b_shifts)), 2), round(float(np.max(s4b_shifts)), 2)],
        "strand_s1C_447_450_max_shift_A": round(float(np.max(s1c_shifts)), 2),
        "strand_s5B_466_473_max_shift_A": round(float(np.max(s5b_shifts)), 2),
        "cterm_tail_474_476_max_shift_A": round(float(np.max(ctail_shifts)), 2),
        "rcl_432_449_mean_max_shift_A": [round(float(np.mean(rcl_shifts)), 2), round(float(np.max(rcl_shifts)), 2)],
        "n_contacts_5A_all_nonseq": len(non_seq),
        "n_contacts_5A_sidechain_hydrophobic": len(sc_non_seq),
        "backbone_hbond_val334_A": round([c["min_heavy_atom_dist_A"] for c in non_seq if c["mature_resseq"] == 334][0], 2),
        "sidechain_hydrophobic_contacts": [
            f"{c['resname']}{c['precursor_resseq']}(mat {c['mature_resseq']}; {c['min_sidechain_dist_A']} A)"
            for c in sorted(sc_non_seq, key=lambda x: x["min_sidechain_dist_A"])
        ],
        "sidechain_volume_change_A3": "+22.9 (Val 140.0 -> Met 162.9 A^3, Harpaz/Zamyatnin)",
    }
    (DATA / "serping1_v480m_structure_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
