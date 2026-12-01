"""Rubric scoring + weight-only Dirichlet vs joint weight & input-uncertainty sensitivity.

Usage: python -m lectin_provenance.src.controls.rank_and_sensitivity
"""

from __future__ import annotations

import csv
import json
from typing import Any

import numpy as np

from lectin_provenance.src.governance.preregister_rubric import REGISTRATION_PATH, RUBRIC_PATH
from lectin_provenance.src.io_utils import TABLES_DIR, load_yaml
from lectin_provenance.src.literature.build_dossiers import DOSSIERS_PATH
from lectin_provenance.src.controls.audit_literature_and_crosswalk import CROSSWALK_CSV
from lectin_provenance.src.controls.profile_crd_pockets import POCKET_DESCRIPTORS_CSV
from lectin_provenance.src.selection.rank_and_sensitivity import CRITERIA, _glycan_category
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV
from workflows.common.manifest import sha256_file

CANDIDATE_SCORES_CSV = TABLES_DIR / "candidate_rubric_scores_reviewed_evidence.csv"
DIRICHLET_SENSITIVITY_CSV = TABLES_DIR / "dirichlet_sensitivity_reviewed_evidence.csv"
JOINT_SENSITIVITY_CSV = TABLES_DIR / "joint_uncertainty_sensitivity.csv"
SEQUENCE_GAPS_CSV = TABLES_DIR / "sequence_gap_priorities_reviewed_evidence.csv"


def main() -> None:
    rubric = load_yaml(RUBRIC_PATH)
    reg = json.loads(REGISTRATION_PATH.read_text(encoding="utf-8"))
    if sha256_file(RUBRIC_PATH) != reg["rubric_sha256"]:
        raise RuntimeError("Pre-registered rubric SHA-256 mismatch!")

    weights = {k: float(rubric["criteria"][k]["weight"]) for k in CRITERIA}
    scales = {k: rubric["criteria"][k].get("scale", {}) for k in CRITERIA}

    with DOSSIERS_PATH.open("r", encoding="utf-8") as h:
        dossiers = {r["candidate_id"]: r for r in csv.DictReader(h)}
    with IDENTITY_CSV.open("r", encoding="utf-8") as h:
        ident_rows = list(csv.DictReader(h))
    with POCKET_DESCRIPTORS_CSV.open("r", encoding="utf-8") as h:
        pockets = {r["candidate_id"]: r for r in csv.DictReader(h)}
    with CROSSWALK_CSV.open("r", encoding="utf-8") as h:
        crosswalk = {r["candidate_id"]: r for r in csv.DictReader(h)}

    scored: list[dict[str, Any]] = []
    for row in ident_rows:
        cid = row["candidate_id"]
        dos = dossiers[cid]
        cw = crosswalk[cid]
        lvl = row["identity_level"]
        grade = dos["anticancer_grade"]

        s_ident = float(scales["identity"][lvl])
        struct_cat = "experimental_complete_assembly" if lvl == "L1" else "none"
        s_struct = float(scales["structure"][struct_cat])
        gly_cat = _glycan_category(cid, dos)
        s_gly = float(scales["glycan_evidence"][gly_cat])
        s_anti = float(scales["anticancer_evidence"][grade])
        s_crd = float(pockets[cid]["conserved_crd_fraction"]) if cid in pockets and lvl in {"L1", "L2"} else 0.0

        total = (
            weights["identity"] * s_ident
            + weights["structure"] * s_struct
            + weights["glycan_evidence"] * s_gly
            + weights["anticancer_evidence"] * s_anti
            + weights["crd_pocket_feasibility"] * s_crd
        )
        scored.append({
            "candidate_id": cid,
            "species": row["species"],
            "lectin": row["lectin"],
            "role": row["role"],
            "identity_level": lvl,
            "bioassayed_prep_identity_status": cw["bioassayed_prep_identity_status"],
            "anticancer_grade": grade,
            "glycan_evidence_category": gly_cat,
            "score_identity": round(s_ident, 4),
            "score_structure": round(s_struct, 4),
            "score_glycan_evidence": round(s_gly, 4),
            "score_anticancer_evidence": round(s_anti, 4),
            "score_crd_pocket_feasibility": round(s_crd, 4),
            "composite_score": round(total, 6),
        })

    scored.sort(key=lambda r: (-r["composite_score"], r["candidate_id"]))
    for rank, r in enumerate(scored, start=1):
        r["overall_rank"] = rank
    bd_only = [r for r in scored if r["role"] == "bd_candidate"]
    for brank, r in enumerate(bd_only, start=1):
        r["bd_candidate_rank"] = brank
    for r in scored:
        r.setdefault("bd_candidate_rank", "")

    with CANDIDATE_SCORES_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(scored[0].keys()))
        w.writeheader()
        w.writerows(scored)

    n_draws = int(rubric["sensitivity"]["dirichlet_draws"])
    conc = float(rubric["sensitivity"]["dirichlet_concentration"])
    seed = int(rubric["sensitivity"]["seed"])
    rng = np.random.default_rng(seed)

    base_vec = np.array([weights[k] for k in CRITERIA])
    score_mat = np.array([
        [r["score_identity"], r["score_structure"], r["score_glycan_evidence"], r["score_anticancer_evidence"], r["score_crd_pocket_feasibility"]]
        for r in scored
    ])
    cids = [r["candidate_id"] for r in scored]
    bd_indices = [i for i, r in enumerate(scored) if r["role"] == "bd_candidate"]
    bd_pos_map = {idx: j for j, idx in enumerate(bd_indices)}

    w_draws = rng.dirichlet(conc * base_vec, size=n_draws)
    draw_scores = w_draws @ score_mat.T
    overall_ranks = np.argsort(np.argsort(-draw_scores, axis=1), axis=1) + 1
    bd_ranks = np.argsort(np.argsort(-draw_scores[:, bd_indices], axis=1), axis=1) + 1

    sens_rows: list[dict[str, Any]] = []
    for idx, r in enumerate(scored):
        rk_vec = overall_ranks[:, idx]
        sc_vec = draw_scores[:, idx]
        bd_rvec = bd_ranks[:, bd_pos_map[idx]] if idx in bd_pos_map else None
        sens_rows.append({
            "candidate_id": r["candidate_id"],
            "role": r["role"],
            "base_composite_score": r["composite_score"],
            "base_overall_rank": r["overall_rank"],
            "base_bd_rank": r["bd_candidate_rank"],
            "dirichlet_score_mean": round(float(np.mean(sc_vec)), 4),
            "dirichlet_score_p05": round(float(np.percentile(sc_vec, 5)), 4),
            "dirichlet_score_p95": round(float(np.percentile(sc_vec, 95)), 4),
            "overall_rank_median": float(np.median(rk_vec)),
            "bd_top2_probability": round(float(np.mean(bd_rvec <= 2)), 4) if bd_rvec is not None else "",
            "bd_rank1_probability": round(float(np.mean(bd_rvec == 1)), 4) if bd_rvec is not None else "",
        })
    with DIRICHLET_SENSITIVITY_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(sens_rows[0].keys()))
        w.writeheader()
        w.writerows(sens_rows)

    # Joint weight + input-uncertainty draws (perturb unverified BD local L1->L3 at p=0.5, provisional B/C grades +/-1 at p=0.25)
    joint_scores = np.zeros_like(draw_scores)
    grade_order = ["D", "C", "B", "A"]
    for d_i in range(n_draws):
        mat_d = score_mat.copy()
        for idx, r in enumerate(scored):
            if r["bioassayed_prep_identity_status"] == "species_mass_specificity_correspondence_unverified_local_prep":
                if rng.random() < 0.5:
                    mat_d[idx, 0] = float(scales["identity"]["L3"])
                    mat_d[idx, 1] = float(scales["structure"]["none"])
                    mat_d[idx, 4] = 0.0
            g = r["anticancer_grade"]
            if g in {"B", "C"} and rng.random() < 0.25:
                gi = grade_order.index(g)
                new_g = grade_order[gi + (1 if rng.random() < 0.5 else -1)]
                mat_d[idx, 3] = float(scales["anticancer_evidence"][new_g])
        joint_scores[d_i] = mat_d @ w_draws[d_i]

    j_overall_ranks = np.argsort(np.argsort(-joint_scores, axis=1), axis=1) + 1
    j_bd_ranks = np.argsort(np.argsort(-joint_scores[:, bd_indices], axis=1), axis=1) + 1

    joint_rows: list[dict[str, Any]] = []
    for idx, r in enumerate(scored):
        sc_vec = joint_scores[:, idx]
        rk_vec = j_overall_ranks[:, idx]
        bd_rvec = j_bd_ranks[:, bd_pos_map[idx]] if idx in bd_pos_map else None
        joint_rows.append({
            "candidate_id": r["candidate_id"],
            "role": r["role"],
            "bioassayed_prep_identity_status": r["bioassayed_prep_identity_status"],
            "joint_score_mean": round(float(np.mean(sc_vec)), 4),
            "joint_score_p05": round(float(np.percentile(sc_vec, 5)), 4),
            "joint_score_p95": round(float(np.percentile(sc_vec, 95)), 4),
            "joint_overall_rank_p05_p95": f"{int(np.percentile(rk_vec, 5))}-{int(np.percentile(rk_vec, 95))}",
            "joint_bd_top2_probability": round(float(np.mean(bd_rvec <= 2)), 4) if bd_rvec is not None else "",
            "joint_bd_rank1_probability": round(float(np.mean(bd_rvec == 1)), 4) if bd_rvec is not None else "",
        })
    with JOINT_SENSITIVITY_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(joint_rows[0].keys()))
        w.writeheader()
        w.writerows(joint_rows)

    gap_rows = [
        {
            "priority_rank": 0,
            "candidate_id": r["candidate_id"],
            "species": r["species"],
            "lectin": r["lectin"],
            "identity_level": r["identity_level"],
            "anticancer_grade": r["anticancer_grade"],
            "glycan_evidence_score": r["score_glycan_evidence"],
            "anticancer_score": r["score_anticancer_evidence"],
            "recommended_experiment": (
                "De novo LC-MS/MS peptide sequencing against species transcriptome/cDNA"
                if r["identity_level"] == "L4"
                else "Targeted peptide mass fingerprinting (PMF) confirming purified BD prep vs unlinked accession"
            ),
        }
        for r in scored if r["identity_level"] in {"L3", "L4"}
    ]
    gap_rows.sort(key=lambda r: (-r["anticancer_score"], -r["glycan_evidence_score"], r["identity_level"], r["candidate_id"]))
    for i, r in enumerate(gap_rows, start=1):
        r["priority_rank"] = i
    with SEQUENCE_GAPS_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(gap_rows[0].keys()))
        w.writeheader()
        w.writerows(gap_rows)

    print(f"Top 3 BD={[r['candidate_id'] for r in bd_only[:3]]}; joint uncertainty saved -> {JOINT_SENSITIVITY_CSV}")


if __name__ == "__main__":
    main()
