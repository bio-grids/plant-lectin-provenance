"""Experimental vs AlphaFold DB structural alignment, CRD pocket RMSD, metal geometry & pLDDT control.

Usage: python -m lectin_provenance.src.structures.evaluate_af2_control
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
from Bio.Align import PairwiseAligner

from lectin_provenance.src.io_utils import REPO_ROOT, TABLES_DIR, now_dhaka
from lectin_provenance.src.structures.assemble_structures import (
    ATLAS_STRUCT_CSV,
    METALS,
    SOLVENT_OR_BUFFER,
    STRUCT_MANIFEST_JSON,
)
from workflows.common.manifest import sha256_file

L1_AF2_CSV = TABLES_DIR / "l1_crystal_vs_af2_alignment.csv"
HELDOUT_AF2_CSV = TABLES_DIR / "heldout_af2_pocket_control_alignment.csv"
ALIGNMENT_SUMMARY = TABLES_DIR / "alignment_summary.json"

ALIGNER = PairwiseAligner()
ALIGNER.mode = "global"
ALIGNER.match_score = 2.0
ALIGNER.mismatch_score = -1.0
ALIGNER.open_gap_score = -5.0
ALIGNER.extend_gap_score = -0.5

# Standard DLL-II 14-residue Gal shell (1-based canonical numbering) when Gal is absent (e.g., 3UK9)
DLLII_GAL_SHELL = {104, 105, 106, 124, 125, 126, 146, 148, 150, 152, 156, 158, 224, 225}


def _ca_residues(chain: gemmi.Chain) -> list[tuple[str, int, gemmi.Residue, gemmi.Position]]:
    out = []
    for res in chain.get_polymer():
        ca = res.find_atom("CA", "\0")
        if ca is None:
            continue
        code = gemmi.one_letter_code([res.name])
        if not code or code == "X":
            continue
        out.append((code, res.seqid.num, res, ca.pos))
    return out


def _best_chain_and_mapping(exp_model: gemmi.Model, af_chain: gemmi.Chain) -> tuple[gemmi.Chain, list[tuple[int, int]]]:
    af_res = _ca_residues(af_chain)
    af_seq = "".join(r[0] for r in af_res)
    best_chain = None
    best_pairs: list[tuple[int, int]] = []
    best_ident = -1

    for ch in exp_model:
        exp_res = _ca_residues(ch)
        if len(exp_res) < 20:
            continue
        exp_seq = "".join(r[0] for r in exp_res)
        aln = ALIGNER.align(exp_seq, af_seq)[0]
        pairs: list[tuple[int, int]] = []
        ident = 0
        for (e0, e1), (a0, a1) in zip(*aln.aligned):
            for k in range(e1 - e0):
                pairs.append((e0 + k, a0 + k))
                if exp_seq[e0 + k] == af_seq[a0 + k]:
                    ident += 1
        if ident > best_ident:
            best_ident = ident
            best_chain = ch
            best_pairs = pairs
    if best_chain is None or len(best_pairs) < 15:
        raise RuntimeError("Failed to align experimental chain to AlphaFold model")
    return best_chain, best_pairs


def _pocket_and_metal_indices(exp_model: gemmi.Model, exp_chain: gemmi.Chain, exp_res_list: list[tuple[str, int, gemmi.Residue, gemmi.Position]], struct_id: str) -> tuple[set[int], set[int]]:
    # Identify bound organic sugar/adenine ligands and Ca2+/Mn2+ atoms nearest to exp_chain
    ligand_pts: list[gemmi.Position] = []
    metal_pts: list[gemmi.Position] = []
    for ch in exp_model:
        for res in ch:
            if res.name in METALS:
                for at in res:
                    metal_pts.append(at.pos)
            elif res.entity_type == gemmi.EntityType.NonPolymer and res.name not in SOLVENT_OR_BUFFER and res.name not in METALS:
                for at in res:
                    ligand_pts.append(at.pos)

    pocket_idx: set[int] = set()
    metal_idx: set[int] = set()
    for idx, (_, seqnum, res, _) in enumerate(exp_res_list):
        if ligand_pts and any(at.pos.dist(lp) <= 5.0 for at in res for lp in ligand_pts):
            pocket_idx.add(idx)
        if metal_pts and any(at.pos.dist(mp) <= 3.5 for at in res for mp in metal_pts):
            metal_idx.add(idx)

    # For apo structures (e.g., 3UK9), fall back to canonical 14-residue Gal shell + metal shell
    if not pocket_idx and struct_id.startswith("DLLII_"):
        for idx, (_, seqnum, _, _) in enumerate(exp_res_list):
            if seqnum in DLLII_GAL_SHELL:
                pocket_idx.add(idx)
    if not pocket_idx:
        # Fallback: residues within 5.5 A of metal site
        pocket_idx = set(metal_idx)
    return pocket_idx, metal_idx


def _rmsd(pts_a: list[gemmi.Position], pts_b: list[gemmi.Position]) -> float | None:
    if not pts_a or len(pts_a) != len(pts_b):
        return None
    sq = sum(a.dist(b) ** 2 for a, b in zip(pts_a, pts_b))
    return round(math.sqrt(sq / len(pts_a)), 4)


def compare_pair(exp_cif: Path, af_cif: Path, struct_id: str) -> dict[str, Any]:
    exp_st = gemmi.read_structure(str(exp_cif))
    af_st = gemmi.read_structure(str(af_cif))
    exp_model = exp_st[0]
    af_chain = af_st[0][0]
    af_res = _ca_residues(af_chain)

    exp_chain, pairs = _best_chain_and_mapping(exp_model, af_chain)
    exp_res = _ca_residues(exp_chain)

    pos_exp = [exp_res[i][3] for i, _ in pairs]
    pos_af = [af_res[j][3] for _, j in pairs]
    sup = gemmi.superpose_positions(pos_exp, pos_af)

    transformed_af = [gemmi.Position(sup.transform.apply(p)) for p in pos_af]
    global_rmsd = _rmsd(pos_exp, transformed_af)

    pocket_exp_idx, metal_exp_idx = _pocket_and_metal_indices(exp_model, exp_chain, exp_res, struct_id)
    exp_to_pair_idx = {ei: k for k, (ei, _) in enumerate(pairs)}

    p_exp, p_af, p_plddts = [], [], []
    for ei in sorted(pocket_exp_idx):
        if ei in exp_to_pair_idx:
            k = exp_to_pair_idx[ei]
            _, aj = pairs[k]
            p_exp.append(pos_exp[k])
            p_af.append(transformed_af[k])
            ca = af_res[aj][2].find_atom("CA", "\0")
            if ca is not None:
                p_plddts.append(float(ca.b_iso))

    m_exp, m_af = [], []
    for ei in sorted(metal_exp_idx):
        if ei in exp_to_pair_idx:
            k = exp_to_pair_idx[ei]
            m_exp.append(pos_exp[k])
            m_af.append(transformed_af[k])

    global_plddts = []
    for _, aj in pairs:
        ca = af_res[aj][2].find_atom("CA", "\0")
        if ca is not None:
            global_plddts.append(float(ca.b_iso))

    return {
        "aligned_ca_pairs": len(pairs),
        "exp_chain_matched": exp_chain.name,
        "global_ca_rmsd_A": global_rmsd,
        "pocket_residues_matched": len(p_exp),
        "pocket_ca_rmsd_A": _rmsd(p_exp, p_af),
        "metal_residues_matched": len(m_exp),
        "metal_ca_rmsd_A": _rmsd(m_exp, m_af),
        "mean_global_plddt": round(float(np.mean(global_plddts)), 2) if global_plddts else None,
        "mean_pocket_plddt": round(float(np.mean(p_plddts)), 2) if p_plddts else None,
    }


def main() -> None:
    manifest = json.loads(STRUCT_MANIFEST_JSON.read_text(encoding="utf-8"))
    rec_map = {r["structure_id"]: r for r in manifest["records"]}
    with ATLAS_STRUCT_CSV.open("r", encoding="utf-8") as h:
        atlas_rows = list(csv.DictReader(h))

    l1_rows: list[dict[str, Any]] = []
    heldout_rows: list[dict[str, Any]] = []

    for row in atlas_rows:
        sid = row["structure_id"]
        rec = rec_map[sid]
        if not rec.get("afdb_cache_path"):
            continue
        metrics = compare_pair(REPO_ROOT / rec["cif_cache_path"], REPO_ROOT / rec["afdb_cache_path"], sid)
        out = {
            "structure_id": sid,
            "candidate_id": row["candidate_id"],
            "pdb_id": row["pdb_id"],
            "uniprot_accession": row["uniprot_accession"],
            "fold_family": row["fold_family"],
            "ligands": row["ligands"],
            **metrics,
        }
        if row["cohort"] == "L1_candidate":
            l1_rows.append(out)
        else:
            heldout_rows.append(out)

    with L1_AF2_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(l1_rows[0].keys()))
        w.writeheader()
        w.writerows(l1_rows)

    with HELDOUT_AF2_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(heldout_rows[0].keys()))
        w.writeheader()
        w.writerows(heldout_rows)

    pocket_rmsds = [r["pocket_ca_rmsd_A"] for r in heldout_rows if r["pocket_ca_rmsd_A"] is not None]
    pocket_plddts = [r["mean_pocket_plddt"] for r in heldout_rows if r["mean_pocket_plddt"] is not None]
    global_rmsds = [r["global_ca_rmsd_A"] for r in heldout_rows if r["global_ca_rmsd_A"] is not None]

    gate = {
        "gate": "af2_pocket_control",
        "evaluated_at": now_dhaka().isoformat(timespec="seconds"),
        "heldout_complexes_count": len(heldout_rows),
        "l1_complexes_count": len(l1_rows),
        "heldout_summary": {
            "median_global_ca_rmsd_A": round(float(np.median(global_rmsds)), 4),
            "median_pocket_ca_rmsd_A": round(float(np.median(pocket_rmsds)), 4),
            "p95_pocket_ca_rmsd_A": round(float(np.percentile(pocket_rmsds, 95)), 4),
            "min_pocket_plddt": round(float(np.min(pocket_plddts)), 2),
            "median_pocket_plddt": round(float(np.median(pocket_plddts)), 2),
        },
        "calibrated_thresholds": {
            "min_acceptable_pocket_plddt": 85.0,
            "max_expected_pocket_ca_rmsd_A": round(float(max(1.5, np.percentile(pocket_rmsds, 95))), 2),
        },
        "hashes": {
            "l1_af2_csv": sha256_file(L1_AF2_CSV),
            "heldout_af2_csv": sha256_file(HELDOUT_AF2_CSV),
        },
    }
    ALIGNMENT_SUMMARY.write_text(json.dumps(gate, indent=2) + "\n", encoding="utf-8")
    print(f"{len(l1_rows)} L1 + {len(heldout_rows)} held-out; heldout median pocket RMSD={gate['heldout_summary']['median_pocket_ca_rmsd_A']} A, median pocket pLDDT={gate['heldout_summary']['median_pocket_plddt']}")


if __name__ == "__main__":
    main()
