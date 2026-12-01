"""Retrospective AFDB vs crystal pocket & metal comparison with carbohydrate CCD whitelist and 1NLS circular-permutation handling.

Usage: python -m lectin_provenance.src.controls.evaluate_af2_control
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
    STRUCT_MANIFEST_JSON,
)
from workflows.common.manifest import sha256_file

L1_AF2_V2_CSV = TABLES_DIR / "l1_crystal_vs_af2_contact_mapping.csv"
HELDOUT_AF2_V2_CSV = TABLES_DIR / "heldout_af2_pocket_control_contact_mapping.csv"
CONTACT_MAPPING_SUMMARY = TABLES_DIR / "contact_mapping_summary.json"

# Carbohydrate CCD residue names (excludes IMD, SER, ADE, etc.)
CARBOHYDRATE_CCDS = {
    "NAG", "NDG", "A2G", "GAL", "GLA", "BGC", "GLC", "MAN", "BMA", "FUC", "FUL",
    "SIA", "LAT", "NGA", "BDP", "XYS", "ARA", "FRU", "SUC", "TRE", "RAM", "G6P",
    "M6P", "NGZ", "0MK", "GCU", "IDS", "XYP", "RIB", "SOR",
}

MIN_VALID_POCKET_RESIDUES = 5
DLLII_GAL_SHELL = {104, 105, 106, 124, 125, 126, 146, 148, 150, 152, 156, 158, 224, 225}

LOCAL_ALIGNER = PairwiseAligner()
LOCAL_ALIGNER.mode = "local"
LOCAL_ALIGNER.match_score = 2.0
LOCAL_ALIGNER.mismatch_score = -1.0
LOCAL_ALIGNER.open_gap_score = -5.0
LOCAL_ALIGNER.extend_gap_score = -0.5

GLOBAL_ALIGNER = PairwiseAligner()
GLOBAL_ALIGNER.mode = "global"
GLOBAL_ALIGNER.match_score = 2.0
GLOBAL_ALIGNER.mismatch_score = -1.0
GLOBAL_ALIGNER.open_gap_score = -5.0
GLOBAL_ALIGNER.extend_gap_score = -0.5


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


def _align_circular_permuted(exp_seq: str, af_seq: str) -> list[tuple[int, int]]:
    """Handle circularly permuted lectins (e.g., 1NLS ConA) by aligning two non-overlapping halves."""
    mid = len(exp_seq) // 2
    pairs: list[tuple[int, int]] = []
    used_af: set[int] = set()
    for offset, sub in ((0, exp_seq[:mid]), (mid, exp_seq[mid:])):
        if len(sub) < 15:
            continue
        aln = LOCAL_ALIGNER.align(sub, af_seq)[0]
        for (e0, e1), (a0, a1) in zip(*aln.aligned):
            for k in range(e1 - e0):
                ei = offset + e0 + k
                aj = a0 + k
                if aj not in used_af:
                    pairs.append((ei, aj))
                    used_af.add(aj)
    pairs.sort()
    return pairs


def _best_chain_and_mapping(exp_model: gemmi.Model, af_chain: gemmi.Chain) -> tuple[gemmi.Chain, list[tuple[int, int]], str]:
    af_res = _ca_residues(af_chain)
    af_seq = "".join(r[0] for r in af_res)
    best_chain = None
    best_pairs: list[tuple[int, int]] = []
    best_ident = -1
    construct_note = "standard_collinear"

    for ch in exp_model:
        exp_res = _ca_residues(ch)
        if len(exp_res) < 20:
            continue
        exp_seq = "".join(r[0] for r in exp_res)
        aln = LOCAL_ALIGNER.align(exp_seq, af_seq)[0]
        pairs: list[tuple[int, int]] = []
        ident = 0
        for (e0, e1), (a0, a1) in zip(*aln.aligned):
            for k in range(e1 - e0):
                pairs.append((e0 + k, a0 + k))
                if exp_seq[e0 + k] == af_seq[a0 + k]:
                    ident += 1
        note = "standard_collinear"
        if len(pairs) < 0.70 * len(exp_res) and len(exp_res) >= 80:
            cp_pairs = _align_circular_permuted(exp_seq, af_seq)
            cp_ident = sum(1 for ei, aj in cp_pairs if exp_seq[ei] == af_seq[aj])
            if cp_ident > ident:
                pairs = cp_pairs
                ident = cp_ident
                note = "circularly_permuted_proprotein_vs_mature_chain"
        if ident > best_ident:
            best_ident = ident
            best_chain = ch
            best_pairs = pairs
            construct_note = note
    if best_chain is not None and len(best_pairs) < 15:
        exp_res = _ca_residues(best_chain)
        exp_seq = "".join(r[0] for r in exp_res)
        aln = GLOBAL_ALIGNER.align(exp_seq, af_seq)[0]
        best_pairs = [(e0 + k, a0 + k) for (e0, e1), (a0, a1) in zip(*aln.aligned) for k in range(e1 - e0)]
    if best_chain is None or len(best_pairs) < 10:
        raise RuntimeError("Failed to align experimental chain to AlphaFold model")
    return best_chain, best_pairs, construct_note


def _pocket_and_metal_indices(
    exp_model: gemmi.Model,
    exp_res_list: list[tuple[str, int, gemmi.Residue, gemmi.Position]],
    struct_id: str,
) -> tuple[set[int], set[int], str]:
    carb_pts: list[gemmi.Position] = []
    noncarb_pts: list[gemmi.Position] = []
    metal_pts: list[gemmi.Position] = []
    for ch in exp_model:
        for res in ch:
            if res.name in METALS:
                for at in res:
                    metal_pts.append(at.pos)
            elif res.name in CARBOHYDRATE_CCDS:
                for at in res:
                    carb_pts.append(at.pos)
            elif res.entity_type == gemmi.EntityType.NonPolymer and res.name not in {"HOH", "DOD"}:
                for at in res:
                    noncarb_pts.append(at.pos)

    chain_cas = [r[3] for r in exp_res_list]
    near_carb = [p for p in carb_pts if any(p.dist(ca) <= 10.0 for ca in chain_cas)]

    pocket_idx: set[int] = set()
    metal_idx: set[int] = set()
    for idx, (_, seqnum, res, _) in enumerate(exp_res_list):
        if near_carb and any(at.pos.dist(lp) <= 5.0 for at in res for lp in near_carb):
            pocket_idx.add(idx)
        if metal_pts and any(at.pos.dist(mp) <= 3.5 for at in res for mp in metal_pts):
            metal_idx.add(idx)

    if near_carb:
        stratum = "holo_carb_evaluable" if len(pocket_idx) >= MIN_VALID_POCKET_RESIDUES else "holo_carb_partial_lt5"
    elif struct_id.startswith("DLLII_") and not near_carb:
        for idx, (_, seqnum, _, _) in enumerate(exp_res_list):
            if seqnum in DLLII_GAL_SHELL:
                pocket_idx.add(idx)
        stratum = "apo_canonical_dllii_shell"
    elif noncarb_pts and any(p.dist(ca) <= 10.0 for p in noncarb_pts for ca in chain_cas):
        stratum = "non_carb_ligand_only"
    elif metal_idx:
        stratum = "apo_metal_shell_only"
    else:
        stratum = "apo_no_ligand"

    return pocket_idx, metal_idx, stratum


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

    exp_chain, pairs, construct_note = _best_chain_and_mapping(exp_model, af_chain)
    exp_res = _ca_residues(exp_chain)

    pos_exp = [exp_res[i][3] for i, _ in pairs]
    pos_af = [af_res[j][3] for _, j in pairs]
    sup = gemmi.superpose_positions(pos_exp, pos_af)
    transformed_af = [gemmi.Position(sup.transform.apply(p)) for p in pos_af]
    global_rmsd = _rmsd(pos_exp, transformed_af)

    pocket_exp_idx, metal_exp_idx, stratum = _pocket_and_metal_indices(exp_model, exp_res, struct_id)
    exp_to_pair_idx = {ei: k for k, (ei, _) in enumerate(pairs)}

    p_exp, p_af, p_plddts = [], [], []
    p_heavy_exp, p_heavy_af = [], []
    for ei in sorted(pocket_exp_idx):
        if ei in exp_to_pair_idx:
            k = exp_to_pair_idx[ei]
            _, aj = pairs[k]
            p_exp.append(pos_exp[k])
            p_af.append(transformed_af[k])
            ca = af_res[aj][2].find_atom("CA", "\0")
            if ca is not None:
                p_plddts.append(float(ca.b_iso))
            af_atoms = {at.name: gemmi.Position(sup.transform.apply(at.pos)) for at in af_res[aj][2] if at.element.name != "H"}
            for at in exp_res[ei][2]:
                if at.element.name != "H" and at.name in af_atoms:
                    p_heavy_exp.append(at.pos)
                    p_heavy_af.append(af_atoms[at.name])

    pocket_local_rmsd = None
    if len(p_exp) >= 3:
        p_af_raw = [pos_af[exp_to_pair_idx[ei]] for ei in sorted(pocket_exp_idx) if ei in exp_to_pair_idx]
        lsup = gemmi.superpose_positions(p_exp, p_af_raw)
        pocket_local_rmsd = _rmsd(p_exp, [gemmi.Position(lsup.transform.apply(p)) for p in p_af_raw])

    m_exp, m_af = [], []
    for ei in sorted(metal_exp_idx):
        if ei in exp_to_pair_idx:
            k = exp_to_pair_idx[ei]
            m_exp.append(pos_exp[k])
            m_af.append(transformed_af[k])

    global_plddts = [
        float(af_res[aj][2].find_atom("CA", "\0").b_iso)
        for _, aj in pairs
        if af_res[aj][2].find_atom("CA", "\0") is not None
    ]

    evaluable_pocket = stratum in {"holo_carb_evaluable", "apo_canonical_dllii_shell"} and len(p_exp) >= MIN_VALID_POCKET_RESIDUES
    return {
        "stratum": stratum,
        "construct_note": construct_note,
        "aligned_ca_pairs": len(pairs),
        "exp_chain_len": len(exp_res),
        "mapping_coverage_pct": round(100.0 * len(pairs) / max(1, len(exp_res)), 1),
        "exp_chain_matched": exp_chain.name,
        "global_ca_rmsd_A": global_rmsd,
        "pocket_residues_matched": len(p_exp),
        "pocket_evaluable": evaluable_pocket,
        "pocket_ca_rmsd_global_sup_A": _rmsd(p_exp, p_af) if evaluable_pocket else None,
        "pocket_ca_rmsd_local_sup_A": pocket_local_rmsd if evaluable_pocket else None,
        "pocket_heavy_atom_rmsd_A": _rmsd(p_heavy_exp, p_heavy_af) if evaluable_pocket else None,
        "metal_residues_matched": len(m_exp),
        "metal_ca_rmsd_A": _rmsd(m_exp, m_af) if len(m_exp) >= 3 else None,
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

    for path, rows in ((L1_AF2_V2_CSV, l1_rows), (HELDOUT_AF2_V2_CSV, heldout_rows)):
        with path.open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    ho_eval = [r for r in heldout_rows if r["pocket_evaluable"]]
    l1_eval = [r for r in l1_rows if r["pocket_evaluable"]]
    ho_rmsds = [r["pocket_ca_rmsd_global_sup_A"] for r in ho_eval if r["pocket_ca_rmsd_global_sup_A"] is not None]
    ho_heavy = [r["pocket_heavy_atom_rmsd_A"] for r in ho_eval if r["pocket_heavy_atom_rmsd_A"] is not None]
    ho_metal = [r["metal_ca_rmsd_A"] for r in heldout_rows if r["metal_ca_rmsd_A"] is not None]

    gate = {
        "gate": "af2_pocket_control",
        "framing": "retrospective_afdb_monomer_comparison",
        "evaluated_at": now_dhaka().isoformat(timespec="seconds"),
        "min_valid_pocket_residues": MIN_VALID_POCKET_RESIDUES,
        "heldout_total_count": len(heldout_rows),
        "heldout_evaluable_pocket_count": len(ho_eval),
        "heldout_evaluable_metal_count": len(ho_metal),
        "l1_total_count": len(l1_rows),
        "l1_evaluable_pocket_count": len(l1_eval),
        "heldout_evaluable_summary": {
            "median_pocket_ca_rmsd_global_sup_A": round(float(np.median(ho_rmsds)), 4) if ho_rmsds else None,
            "max_pocket_ca_rmsd_global_sup_A": round(float(np.max(ho_rmsds)), 4) if ho_rmsds else None,
            "median_pocket_heavy_atom_rmsd_A": round(float(np.median(ho_heavy)), 4) if ho_heavy else None,
            "median_metal_ca_rmsd_A": round(float(np.median(ho_metal)), 4) if ho_metal else None,
        },
        "hashes": {
            "l1_af2_csv": sha256_file(L1_AF2_V2_CSV),
            "heldout_af2_csv": sha256_file(HELDOUT_AF2_V2_CSV),
        },
    }
    CONTACT_MAPPING_SUMMARY.write_text(json.dumps(gate, indent=2) + "\n", encoding="utf-8")
    print(
        f"AFDB comparison: heldout evaluable={len(ho_eval)}/{len(heldout_rows)} "
        f"(median pocket Ca RMSD={gate['heldout_evaluable_summary']['median_pocket_ca_rmsd_global_sup_A']} A), "
        f"L1 evaluable={len(l1_eval)}/{len(l1_rows)}"
    )


if __name__ == "__main__":
    main()
