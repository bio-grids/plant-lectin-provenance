"""Fpocket 3D CRD descriptors, site conservation, and glycan plausibility matrix.

Usage: python -m lectin_provenance.src.structures.profile_crd_pockets
"""

from __future__ import annotations

import csv
import json
import math
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.SASA import ShrakeRupley

from lectin_provenance.src.io_utils import ALIGN_DIR, REPO_ROOT, TABLES_DIR
from lectin_provenance.src.literature.build_dossiers import DOSSIERS_PATH
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV
from lectin_provenance.src.structures.assemble_structures import (
    ATLAS_STRUCT_CSV,
    L1_CANDIDATE_PDBS,
    METALS,
    SOLVENT_OR_BUFFER,
    STRUCT_MANIFEST_JSON,
)

POCKET_DESC_CSV = TABLES_DIR / "crd_pocket_descriptors_reference_alignment.csv"
CONSERVATION_CSV = TABLES_DIR / "crd_residue_conservation_reference_alignment.csv"
PLAUSIBILITY_CSV = TABLES_DIR / "glycan_plausibility_initial_descriptors.csv"

AROMATIC_RES = {"TRP", "TYR", "PHE"}
POLAR_CLAMP_RES = {"ASP", "ASN", "GLU", "GLN", "HIS", "ARG", "LYS", "SER", "THR"}

# Canonical DLL-II 3UL2/B3EWQ9 metal & sugar-binding residues (1-based)
DLLII_METAL_RES = {146, 148, 150, 152, 156, 161}
DLLII_SUGAR_RES = {104, 105, 106, 124, 125, 126, 148, 150, 152, 156, 224, 225}


def _read_mafft_alignment(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    curr = ""
    for ln in path.read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            curr = ln[1:].split()[0]
            seqs[curr] = []
        elif curr:
            seqs[curr].append(ln)
    return {k: "".join(v) for k, v in seqs.items()}


def _column_shannon_entropies(aln_map: dict[str, str], target_prefix: str) -> dict[int, float]:
    """Return 0-based target residue index -> Shannon entropy (bits, max ~4.32)."""
    target_key = next((k for k in aln_map if k.startswith(target_prefix)), None)
    if target_key is None:
        return {}
    t_seq = aln_map[target_key]
    all_seqs = list(aln_map.values())
    entropies: dict[int, float] = {}
    res_idx = 0
    for col_i, ch in enumerate(t_seq):
        if ch == "-":
            continue
        col_chars = [s[col_i] for s in all_seqs if col_i < len(s) and s[col_i] != "-"]
        cnt = Counter(col_chars)
        total = sum(cnt.values())
        h = -sum((c / total) * math.log2(c / total) for c in cnt.values() if c > 0) if total > 0 else 0.0
        entropies[res_idx] = h
        res_idx += 1
    return entropies


def _export_receptor_metal_pdb(cif_path: Path, out_pdb: Path) -> tuple[gemmi.Position, list[gemmi.Residue], gemmi.Chain]:
    """Export single biological receptor chain + coordinated Ca2+/Mn2+ (retaining metals) and return CRD center."""
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    # Pick polymer chain nearest to a bound non-buffer sugar/ligand (or longest chain A)
    ligand_positions: list[gemmi.Position] = []
    metal_positions: list[gemmi.Position] = []
    for ch in model:
        for res in ch:
            if res.name in METALS:
                for at in res:
                    metal_positions.append(at.pos)
            elif res.entity_type == gemmi.EntityType.NonPolymer and res.name not in SOLVENT_OR_BUFFER:
                for at in res:
                    ligand_positions.append(at.pos)

    poly_chains = [ch for ch in model if ch.get_polymer().length() >= 40]
    best_chain = poly_chains[0]
    if ligand_positions:
        best_dist = 1e9
        for ch in poly_chains:
            for res in ch.get_polymer():
                for at in res:
                    d = min(at.pos.dist(lp) for lp in ligand_positions)
                    if d < best_dist:
                        best_dist = d
                        best_chain = ch
                    break

    # Compute local ligand center nearest to best_chain
    chain_pts = [at.pos for res in best_chain.get_polymer() for at in res if at.name == "CA"]
    near_lig = [lp for lp in ligand_positions if any(lp.dist(cp) <= 10.0 for cp in chain_pts)]
    if near_lig:
        crd_center = gemmi.Position(
            sum(p.x for p in near_lig) / len(near_lig),
            sum(p.y for p in near_lig) / len(near_lig),
            sum(p.z for p in near_lig) / len(near_lig),
        )
    else:
        near_met = [mp for mp in metal_positions if any(mp.dist(cp) <= 10.0 for cp in chain_pts)]
        if near_met:
            crd_center = gemmi.Position(
                sum(p.x for p in near_met) / len(near_met),
                sum(p.y for p in near_met) / len(near_met),
                sum(p.z for p in near_met) / len(near_met),
            )
        else:
            crd_center = chain_pts[len(chain_pts) // 2]

    # Build clean receptor + coordinated Ca2+/Mn2+ structure (no organic sugars/waters so fpocket sees cavity)
    out_st = gemmi.Structure()
    out_st.name = st.name
    out_model = gemmi.Model("1")
    new_ch = gemmi.Chain("A")
    for res in best_chain.get_polymer():
        new_ch.add_residue(res)
    m_idx = 1
    for ch in model:
        for res in ch:
            if res.name in METALS and any(at.pos.dist(cp) <= 6.0 for at in res for cp in chain_pts):
                mres = res.clone()
                mres.seqid = gemmi.SeqId(9000 + m_idx, " ")
                new_ch.add_residue(mres)
                m_idx += 1
    out_model.add_chain(new_ch)
    out_st.add_model(out_model)
    out_st.write_pdb(str(out_pdb))
    return crd_center, list(best_chain.get_polymer()), best_chain


def _run_fpocket_best_crd(pdb_path: Path, crd_center: gemmi.Position) -> dict[str, Any]:
    """Run fpocket and select pocket closest to CRD center."""
    cmd = ["fpocket", "-f", str(pdb_path), "-m", "2.8", "-M", "6.2"]
    subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out_dir = pdb_path.parent / f"{pdb_path.stem}_out"
    info_file = out_dir / f"{pdb_path.stem}_info.txt"
    pockets_dir = out_dir / "pockets"

    parsed_pockets: dict[int, dict[str, float]] = {}
    curr_id: int | None = None
    if info_file.is_file():
        for ln in info_file.read_text(encoding="utf-8").splitlines():
            m = re.match(r"Pocket\s+(\d+)\s*:", ln.strip())
            if m:
                curr_id = int(m.group(1))
                parsed_pockets[curr_id] = {}
            elif curr_id is not None and ":" in ln:
                k, v = ln.split(":", 1)
                try:
                    parsed_pockets[curr_id][k.strip()] = float(v.strip())
                except ValueError:
                    pass

    best_pid, best_dist = None, 1e9
    if pockets_dir.is_dir():
        for pf in sorted(pockets_dir.glob("pocket*_atm.pdb")):
            m = re.search(r"pocket(\d+)_atm", pf.name)
            if not m:
                continue
            pid = int(m.group(1))
            st = gemmi.read_structure(str(pf))
            pts = [at.pos for ch in st[0] for res in ch for at in res]
            if not pts:
                continue
            dmin = min(p.dist(crd_center) for p in pts)
            if dmin < best_dist:
                best_dist = dmin
                best_pid = pid

    if best_pid is not None and best_pid in parsed_pockets and best_dist <= 8.0:
        p = parsed_pockets[best_pid]
        return {
            "fpocket_matched": True,
            "fpocket_id": best_pid,
            "fpocket_dist_A": round(best_dist, 2),
            "fpocket_score": round(p.get("Score", 0.0), 4),
            "fpocket_druggability": round(p.get("Druggability Score", 0.0), 4),
            "fpocket_volume_A3": round(p.get("Volume", 0.0), 2),
            "fpocket_hydrophobicity": round(p.get("Hydrophobicity score", 0.0), 3),
            "fpocket_polarity": round(p.get("Polarity score", 0.0), 3),
            "fpocket_alpha_spheres": int(p.get("Number of Alpha Spheres", 0)),
        }
    return {
        "fpocket_matched": False,
        "fpocket_id": 0,
        "fpocket_dist_A": round(best_dist, 2) if best_dist < 1e8 else -1.0,
        "fpocket_score": 0.0,
        "fpocket_druggability": 0.0,
        "fpocket_volume_A3": 0.0,
        "fpocket_hydrophobicity": 0.0,
        "fpocket_polarity": 0.0,
        "fpocket_alpha_spheres": 0,
    }


def main() -> None:
    manifest = json.loads(STRUCT_MANIFEST_JSON.read_text(encoding="utf-8"))
    rec_map = {r["structure_id"]: r for r in manifest["records"]}
    with IDENTITY_CSV.open("r", encoding="utf-8") as h:
        ident_rows = list(csv.DictReader(h))
    with DOSSIERS_PATH.open("r", encoding="utf-8") as h:
        dossiers = {r["candidate_id"]: r for r in csv.DictReader(h)}

    # Load MAFFT alignments for Shannon entropy conservation
    aln_cache = {
        "Legume L-type": _read_mafft_alignment(ALIGN_DIR / "legume_l_type_mafft.fasta"),
        "Ricin-B": _read_mafft_alignment(ALIGN_DIR / "ricin_b_mafft.fasta"),
        "Jacalin-related": _read_mafft_alignment(ALIGN_DIR / "jacalin_related_mafft.fasta"),
    }

    sr = ShrakeRupley()
    pdb_parser = PDBParser(QUIET=True)

    pocket_rows: list[dict[str, Any]] = []
    cons_rows: list[dict[str, Any]] = []
    conserved_frac_by_cid: dict[str, float] = {}
    druggability_by_cid: dict[str, float] = {}

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        for cid, acc, fold, pdbs in L1_CANDIDATE_PDBS:
            lead_pdb = pdbs[0]
            sid = f"{cid}_{lead_pdb}"
            cif_path = REPO_ROOT / rec_map[sid]["cif_cache_path"]
            rec_pdb = tmp / f"{sid}.pdb"
            crd_center, poly_res, _ = _export_receptor_metal_pdb(cif_path, rec_pdb)
            fp = _run_fpocket_best_crd(rec_pdb, crd_center)

            # Compute deterministic Shrake-Rupley SASA + aromatic/polar pocket shell
            struct_bio = pdb_parser.get_structure(sid, str(rec_pdb))
            sr.compute(struct_bio[0], level="R")
            sasa_map = {r.id[1]: r.sasa for r in struct_bio[0]["A"] if r.id[0] == " "}

            shell_res = [
                (i, r) for i, r in enumerate(poly_res)
                if any(at.pos.dist(crd_center) <= 7.5 for at in r)
            ]
            aromatics = [r.name for _, r in shell_res if r.name in AROMATIC_RES]
            polars = [r.name for _, r in shell_res if r.name in POLAR_CLAMP_RES]
            shell_sasa = sum(sasa_map.get(r.seqid.num, 0.0) for _, r in shell_res)

            # Shannon entropy over CRD shell residues from the family alignment
            aln_dict = aln_cache.get(fold, {})
            ent_map = _column_shannon_entropies(aln_dict, f"CAND_{cid}_")
            shell_entropies = [ent_map[i] for i, _ in shell_res if i in ent_map]
            mean_entropy = float(np.mean(shell_entropies)) if shell_entropies else 1.5
            # Low-entropy fraction (< 1.5 bits) = conserved CRD positions
            conserved_frac = (
                sum(1 for h_val in shell_entropies if h_val < 1.5) / len(shell_entropies)
                if shell_entropies else 0.0
            )
            conserved_frac_by_cid[cid] = round(conserved_frac, 4)
            druggability_by_cid[cid] = fp["fpocket_druggability"]

            pocket_rows.append({
                "candidate_id": cid,
                "structure_id": sid,
                "pdb_id": lead_pdb,
                "fold_family": fold,
                "crd_center_xyz": f"{crd_center.x:.2f};{crd_center.y:.2f};{crd_center.z:.2f}",
                "shell_residues_7_5A": len(shell_res),
                "aromatic_chpi_count": len(aromatics),
                "polar_clamp_count": len(polars),
                "pocket_shell_sasa_A2": round(shell_sasa, 2),
                "mean_crd_shannon_entropy_bits": round(mean_entropy, 4),
                "conserved_crd_fraction": round(conserved_frac, 4),
                **fp,
            })

            # site conservation summary
            if fold == "Legume L-type":
                motif_label = "Ca2+/Mn2+ loop (E146/D148/F150/N152/D156/H161) + Asp/Asn/Gly/Trp sugar clamp"
            elif fold == "Ricin-B":
                motif_label = "Beta-trefoil QxW triad + Asp/Asn/Gln/Tyr galactose pocket"
            else:
                motif_label = "Jacalin beta-prism GxxxD loop + Gly1/Tyr/Trp carbohydrate pocket"
            cons_rows.append({
                "candidate_id": cid,
                "fold_family": fold,
                "lead_pdb": lead_pdb,
                "canonical_crd_motif": motif_label,
                "shell_residues_evaluated": len(shell_entropies),
                "conserved_lt_1_5bits_count": sum(1 for h_val in shell_entropies if h_val < 1.5),
                "conserved_crd_fraction": round(conserved_frac, 4),
                "mean_shannon_entropy_bits": round(mean_entropy, 4),
                "aromatic_chpi_present": len(aromatics) > 0,
            })

    with POCKET_DESC_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(pocket_rows[0].keys()))
        w.writeheader()
        w.writerows(pocket_rows)

    with CONSERVATION_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(cons_rows[0].keys()))
        w.writeheader()
        w.writerows(cons_rows)

    # unified 22-lectin druggability and glycan-motif plausibility matrix (no docking)
    matrix_rows: list[dict[str, Any]] = []
    for row in ident_rows:
        cid = row["candidate_id"]
        dos = dossiers[cid]
        sugars_lit = dos.get("inhibitory_sugars", "")
        low_s = sugars_lit.lower()
        taca_tag = "Gal/GalNAc/TF-Tn plausible" if any(k in low_s for k in ("galacto", "galnac", "lactose", "t-antigen")) else (
            "Mannose/Man9-core plausible" if "mann" in low_s else "Unresolved or chitin/glucoside"
        )
        if cid == "DLLII":
            sugars_lit = "D-galactose;lactose;GalNAc (PMID 22613075)"
            taca_tag = "Gal/GalNAc/TF-Tn plausible"
        elif cid == "FRIL":
            sugars_lit = "Man9GlcNAc2;LewisX;alpha-mannoside (PMID 41786775)"
            taca_tag = "Mannose/Man9 + LewisX plausible"
        elif cid == "TCSL":
            sugars_lit = "D-galactose;methyl-beta-D-galactopyranoside;lactose"
            taca_tag = "Gal/TF-Tn plausible"
        elif cid in {"JACALIN", "PNA", "SBA"}:
            taca_tag = "Gal/GalNAc/TF-Tn reference"
        elif cid in {"PEA", "LCA"}:
            taca_tag = "Man/Glc core reference"

        matrix_rows.append({
            "candidate_id": cid,
            "species": row["species"],
            "lectin": row["lectin"],
            "role": row["role"],
            "identity_level": row["identity_level"],
            "anticancer_grade": dos["anticancer_grade"],
            "single_network": dos["single_network"],
            "fold_class": row["fold_class"],
            "literature_inhibitory_sugars": sugars_lit or "none_verified_in_registry",
            "taca_motif_plausibility": taca_tag,
            "conserved_crd_fraction": conserved_frac_by_cid.get(cid, 0.0),
            "fpocket_druggability": druggability_by_cid.get(cid, 0.0),
            "eligible_for_3d_modeling": row["eligible_for_3d_modeling"],
        })

    with PLAUSIBILITY_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(matrix_rows[0].keys()))
        w.writeheader()
        w.writerows(matrix_rows)

    print(f"{len(pocket_rows)} L1 pockets, {len(cons_rows)} conservation profiles, {len(matrix_rows)} plausibility rows")


if __name__ == "__main__":
    main()
