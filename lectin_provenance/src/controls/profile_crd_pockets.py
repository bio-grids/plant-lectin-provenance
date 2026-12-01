"""Remapped sequence-to-structure conservation entropy, atom-level CH-pi geometry, and cavity descriptors.

Usage: python -m lectin_provenance.src.controls.profile_crd_pockets
"""

from __future__ import annotations

import csv
import json
import math
import tempfile
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

from lectin_provenance.src.io_utils import ALIGN_DIR, REPO_ROOT, TABLES_DIR
from lectin_provenance.src.literature.build_dossiers import DOSSIERS_PATH
from lectin_provenance.src.controls.evaluate_af2_control import CARBOHYDRATE_CCDS
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV
from lectin_provenance.src.structures.assemble_structures import L1_CANDIDATE_PDBS, METALS, STRUCT_MANIFEST_JSON
from lectin_provenance.src.structures.profile_crd_pockets import (
    AROMATIC_RES,
    POLAR_CLAMP_RES,
    _column_shannon_entropies,
    _export_receptor_metal_pdb,
    _read_mafft_alignment,
    _run_fpocket_best_crd,
)

POCKET_DESCRIPTORS_CSV = TABLES_DIR / "crd_pocket_descriptors_pocket_alignment.csv"
SITE_CONSERVATION_CSV = TABLES_DIR / "crd_residue_conservation_pocket_alignment.csv"
GLYCAN_PLAUSIBILITY_CSV = TABLES_DIR / "glycan_plausibility_recomputed_descriptors.csv"

PYRANOSE_ATOMS = ("C1", "C2", "C3", "C4", "C5", "O5")
AROMATIC_RINGS = {
    "TRP": (("CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"), ("CG", "CD1", "NE1", "CE2", "CD2")),
    "TYR": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
    "PHE": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
}

ALIGNER = PairwiseAligner()
ALIGNER.mode = "local"
ALIGNER.match_score = 2.0
ALIGNER.mismatch_score = -1.0
ALIGNER.open_gap_score = -5.0
ALIGNER.extend_gap_score = -0.5


def _ring_geom(pts: list[gemmi.Position]) -> tuple[np.ndarray, np.ndarray]:
    arr = np.array([[p.x, p.y, p.z] for p in pts], dtype=float)
    centroid = arr.mean(axis=0)
    centered = arr - centroid
    _, _, vt = np.linalg.svd(centered)
    normal = vt[-1]
    normal /= max(np.linalg.norm(normal), 1e-8)
    return centroid, normal


def _compute_chpi_contacts(cif_path: Path, best_chain_name: str, crd_center: gemmi.Position) -> dict[str, Any]:
    """Measure atom-level pyranose-to-aromatic CH-pi centroid distance (<=4.5 A) and plane normal angle (<=40 deg)."""
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    target_chain = next((ch for ch in model if ch.name == best_chain_name), model[0])

    sugar_rings: list[tuple[np.ndarray, np.ndarray]] = []
    for ch in model:
        for res in ch:
            if res.name in CARBOHYDRATE_CCDS:
                pts = [res.find_atom(an, "\0").pos for an in PYRANOSE_ATOMS if res.find_atom(an, "\0") is not None]
                if len(pts) >= 5 and any(p.dist(crd_center) <= 8.0 for p in pts):
                    sugar_rings.append(_ring_geom(pts))

    if not sugar_rings:
        return {"chpi_geometric_contacts_count": 0, "chpi_min_centroid_dist_A": None, "chpi_min_angle_deg": None, "chpi_residues": ""}

    contacts = 0
    min_dist = 999.0
    best_angle = None
    hit_res: list[str] = []
    for res in target_chain.get_polymer():
        if res.name not in AROMATIC_RINGS:
            continue
        for ring_atoms in AROMATIC_RINGS[res.name]:
            pts = [res.find_atom(an, "\0").pos for an in ring_atoms if res.find_atom(an, "\0") is not None]
            if len(pts) < len(ring_atoms):
                continue
            ac, anorm = _ring_geom(pts)
            for sc, snorm in sugar_rings:
                d = float(np.linalg.norm(ac - sc))
                cos_ang = min(1.0, max(-1.0, float(abs(np.dot(ac - sc, anorm)) / max(d, 1e-8))))
                ang_from_normal = math.degrees(math.acos(cos_ang))
                if d < min_dist:
                    min_dist = d
                    best_angle = ang_from_normal
                if d <= 4.5 and ang_from_normal <= 40.0:
                    contacts += 1
                    hit_res.append(f"{res.name}{res.seqid.num}")
    return {
        "chpi_geometric_contacts_count": contacts,
        "chpi_min_centroid_dist_A": round(min_dist, 3) if min_dist < 900 else None,
        "chpi_min_angle_deg": round(best_angle, 2) if best_angle is not None else None,
        "chpi_residues": ";".join(sorted(set(hit_res))),
    }


def _map_struct_to_aln_indices(poly_res: list[gemmi.Residue], aln_dict: dict[str, str], target_prefix: str) -> tuple[dict[int, int], float]:
    """Align crystal polymer sequence to the MAFFT target sequence and return {poly_idx: target_seq_idx}."""
    target_key = next((k for k in aln_dict if k.startswith(target_prefix)), None)
    if target_key is None:
        return {}, 0.0
    t_seq = aln_dict[target_key].replace("-", "")
    p_seq = "".join(gemmi.one_letter_code([r.name]) or "X" for r in poly_res)
    aln = ALIGNER.align(p_seq, t_seq)[0]
    mapping: dict[int, int] = {}
    for (p0, p1), (t0, t1) in zip(*aln.aligned):
        for k in range(p1 - p0):
            mapping[p0 + k] = t0 + k
    cov = round(100.0 * len(mapping) / max(1, len(p_seq)), 1)
    return mapping, cov


def main() -> None:
    manifest = json.loads(STRUCT_MANIFEST_JSON.read_text(encoding="utf-8"))
    rec_map = {r["structure_id"]: r for r in manifest["records"]}
    with IDENTITY_CSV.open("r", encoding="utf-8") as h:
        ident_rows = list(csv.DictReader(h))
    with DOSSIERS_PATH.open("r", encoding="utf-8") as h:
        dossiers = {r["candidate_id"]: r for r in csv.DictReader(h)}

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
    cavity_by_cid: dict[str, float] = {}

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        for cid, acc, fold, pdbs in L1_CANDIDATE_PDBS:
            lead_pdb = pdbs[0]
            sid = f"{cid}_{lead_pdb}"
            cif_path = REPO_ROOT / rec_map[sid]["cif_cache_path"]
            rec_pdb = tmp / f"{sid}.pdb"
            crd_center, poly_res, best_chain = _export_receptor_metal_pdb(cif_path, rec_pdb)
            fp = _run_fpocket_best_crd(rec_pdb, crd_center)
            chpi = _compute_chpi_contacts(cif_path, best_chain.name, crd_center)

            struct_bio = pdb_parser.get_structure(sid, str(rec_pdb))
            sr.compute(struct_bio[0], level="R")
            sasa_map = {r.id[1]: r.sasa for r in struct_bio[0]["A"] if r.id[0] == " "}

            shell_res = [(i, r) for i, r in enumerate(poly_res) if any(at.pos.dist(crd_center) <= 7.5 for at in r)]
            aromatics = [r.name for _, r in shell_res if r.name in AROMATIC_RES]
            polars = [r.name for _, r in shell_res if r.name in POLAR_CLAMP_RES]
            shell_sasa = sum(sasa_map.get(r.seqid.num, 0.0) for _, r in shell_res)

            aln_dict = aln_cache.get(fold, {})
            ent_map = _column_shannon_entropies(aln_dict, f"CAND_{cid}_")
            idx_map, map_cov = _map_struct_to_aln_indices(poly_res, aln_dict, f"CAND_{cid}_")
            shell_entropies = [ent_map[idx_map[i]] for i, _ in shell_res if i in idx_map and idx_map[i] in ent_map]
            mean_entropy = float(np.mean(shell_entropies)) if shell_entropies else 1.5
            conserved_frac = (sum(1 for hv in shell_entropies if hv < 1.5) / len(shell_entropies)) if shell_entropies else 0.0

            conserved_frac_by_cid[cid] = round(conserved_frac, 4)
            cavity_by_cid[cid] = fp["fpocket_druggability"]

            pocket_rows.append({
                "candidate_id": cid,
                "structure_id": sid,
                "pdb_id": lead_pdb,
                "fold_family": fold,
                "seq_to_struct_mapping_coverage_pct": map_cov,
                "shell_residues_7_5A": len(shell_res),
                "shell_residues_mapped": len(shell_entropies),
                "aromatic_shell_count": len(aromatics),
                "polar_clamp_count": len(polars),
                "pocket_shell_sasa_A2": round(shell_sasa, 2),
                "mean_crd_shannon_entropy_bits": round(mean_entropy, 4),
                "conserved_crd_fraction": round(conserved_frac, 4),
                **chpi,
                "fpocket_small_molecule_cavity_score": fp["fpocket_druggability"],
                "fpocket_volume_A3": fp["fpocket_volume_A3"],
            })

            cons_rows.append({
                "candidate_id": cid,
                "fold_family": fold,
                "lead_pdb": lead_pdb,
                "seq_to_struct_mapping_coverage_pct": map_cov,
                "shell_residues_evaluated": len(shell_entropies),
                "conserved_lt_1_5bits_count": sum(1 for hv in shell_entropies if hv < 1.5),
                "conserved_crd_fraction": round(conserved_frac, 4),
                "mean_shannon_entropy_bits": round(mean_entropy, 4),
                "chpi_geometric_contacts_count": chpi["chpi_geometric_contacts_count"],
            })

    for path, rows in ((POCKET_DESCRIPTORS_CSV, pocket_rows), (SITE_CONSERVATION_CSV, cons_rows)):
        with path.open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    # Glycan plausibility matrix with explicit evidence citations
    SOURCE_MAP = {
        "DLLII": ("D-galactose;lactose;GalNAc", "Gal/GalNAc/TF-Tn plausible", "PMID 22613075 (ITC) & PDB 3UJQ/3UL2"),
        "FRIL": ("Man9GlcNAc2;LewisX;alpha-mannoside", "Mannose/Man9 + LewisX plausible", "PMID 41786775 & PDB 9VBW/1QMO"),
        "TCSL": ("D-galactose;methyl-beta-D-galactopyranoside;lactose", "Gal/TF-Tn plausible", "PMID 22185504 & PDB 4HR6/5Y97"),
        "JACALIN": ("T-antigen (Gal-beta1-3GalNAc);Me-alpha-Gal", "Gal/GalNAc/TF-Tn reference", "PMID 12206779 & PDB 1JAC"),
        "PNA": ("T-antigen;lactose;D-galactose", "Gal/GalNAc/TF-Tn reference", "PMID 8278370 & PDB 2PEL"),
        "SBA": ("GalNAc;D-galactose", "Gal/GalNAc/TF-Tn reference", "PMID 7711015 & PDB 2SBA"),
        "LCA": ("D-mannose;D-glucose", "Man/Glc core reference", "PMID 8260509 & PDB 2LAL"),
    }
    matrix_rows: list[dict[str, Any]] = []
    for row in ident_rows:
        cid = row["candidate_id"]
        dos = dossiers[cid]
        if cid in SOURCE_MAP:
            sugars_lit, taca_tag, src = SOURCE_MAP[cid]
        else:
            sugars_lit = dos.get("inhibitory_sugars", "") or "none_verified_in_registry"
            low_s = sugars_lit.lower()
            taca_tag = (
                "Gal/GalNAc/TF-Tn plausible" if any(k in low_s for k in ("galacto", "galnac", "lactose", "t-antigen"))
                else ("Mannose/Man9-core plausible" if "mann" in low_s else "Unresolved or chitin/glucoside")
            )
            src = f"Registry dossier PMIDs: {dos.get('anticancer_pmids') or 'unlinked'}"

        matrix_rows.append({
            "candidate_id": cid,
            "species": row["species"],
            "lectin": row["lectin"],
            "role": row["role"],
            "identity_level": row["identity_level"],
            "anticancer_grade": dos["anticancer_grade"],
            "literature_inhibitory_sugars": sugars_lit,
            "glycan_evidence_source": src,
            "taca_motif_plausibility": taca_tag,
            "conserved_crd_fraction": conserved_frac_by_cid.get(cid, 0.0),
            "fpocket_small_molecule_cavity_score": cavity_by_cid.get(cid, 0.0),
            "eligible_for_3d_modeling": row["eligible_for_3d_modeling"],
        })

    with GLYCAN_PLAUSIBILITY_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(matrix_rows[0].keys()))
        w.writeheader()
        w.writerows(matrix_rows)

    print(f"{len(pocket_rows)} remapped L1 pockets -> {POCKET_DESCRIPTORS_CSV}; {len(matrix_rows)} matrix rows -> {GLYCAN_PLAUSIBILITY_CSV}")


if __name__ == "__main__":
    main()
