"""Pre-registered rubric scoring, 1,000-draw Dirichlet sensitivity & sequencing priorities.

Usage: python -m lectin_provenance.src.selection.rank_and_sensitivity
"""

from __future__ import annotations

import csv
import json
from typing import Any

import numpy as np

from lectin_provenance.src.governance.preregister_rubric import REGISTRATION_PATH, RUBRIC_PATH
from lectin_provenance.src.io_utils import TABLES_DIR, load_yaml
from lectin_provenance.src.literature.build_dossiers import DOSSIERS_PATH
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV
from lectin_provenance.src.structures.profile_crd_pockets import POCKET_DESC_CSV
from workflows.common.manifest import sha256_file

SCORES_CSV = TABLES_DIR / "candidate_rubric_scores_fixed_evidence.csv"
DIRICHLET_SUMMARY_CSV = TABLES_DIR / "dirichlet_sensitivity_fixed_evidence.csv"
DIRICHLET_DRAWS_CSV = TABLES_DIR / "dirichlet_draws.csv"
LOCO_CSV = TABLES_DIR / "loco_sensitivity.csv"
SEQ_GAP_CSV = TABLES_DIR / "sequence_gap_priorities_fixed_evidence.csv"

CRITERIA = ("identity", "structure", "glycan_evidence", "anticancer_evidence", "crd_pocket_feasibility")


def _glycan_category(cid: str, dossier: dict[str, str]) -> str:
    if cid in {"DLLII", "FRIL", "TCSL", "JACALIN", "PNA", "SBA", "LCA"}:
        return "array_or_quantitative_binding_with_sugar_inhibition"
    if (dossier.get("inhibitory_sugars") or "").strip():
        return "named_sugar_inhibition_of_hemagglutination"
    if cid in {"MZSL", "STL", "AGL", "PEA"}:
        return "hemagglutination_only"
    return "none"


def main() -> None:
    # Verify that the rubric still matches its registered hash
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
    with POCKET_DESC_CSV.open("r", encoding="utf-8") as h:
        pockets = {r["candidate_id"]: r for r in csv.DictReader(h)}

    scored: list[dict[str, Any]] = []
    for row in ident_rows:
        cid = row["candidate_id"]
        dos = dossiers[cid]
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
            "anticancer_grade": grade,
            "single_network": dos["single_network"],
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

    with SCORES_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(scored[0].keys()))
        w.writeheader()
        w.writerows(scored)

    # 1,000 Dirichlet weight draws (concentration * base_weights, seed=2026)
    n_draws = int(rubric["sensitivity"]["dirichlet_draws"])
    conc = float(rubric["sensitivity"]["dirichlet_concentration"])
    seed = int(rubric["sensitivity"]["seed"])
    rng = np.random.default_rng(seed)

    base_vec = np.array([weights[k] for k in CRITERIA])
    score_mat = np.array([
        [r["score_identity"], r["score_structure"], r["score_glycan_evidence"], r["score_anticancer_evidence"], r["score_crd_pocket_feasibility"]]
        for r in scored
    ])  # (22, 5)
    cids = [r["candidate_id"] for r in scored]
    bd_indices = [i for i, r in enumerate(scored) if r["role"] == "bd_candidate"]

    w_draws = rng.dirichlet(conc * base_vec, size=n_draws)  # (1000, 5)
    draw_scores = w_draws @ score_mat.T  # (1000, 22)

    # Save raw draws summary for BD top candidates + all candidates rank distributions
    draw_rows: list[dict[str, Any]] = []
    overall_ranks = np.argsort(np.argsort(-draw_scores, axis=1), axis=1) + 1  # (1000, 22)
    bd_sub_scores = draw_scores[:, bd_indices]
    bd_ranks = np.argsort(np.argsort(-bd_sub_scores, axis=1), axis=1) + 1

    for d_i in range(n_draws):
        for j, idx in enumerate(bd_indices):
            draw_rows.append({
                "draw_id": d_i + 1,
                "candidate_id": cids[idx],
                "score": round(float(draw_scores[d_i, idx]), 5),
                "overall_rank": int(overall_ranks[d_i, idx]),
                "bd_rank": int(bd_ranks[d_i, j]),
            })
    with DIRICHLET_DRAWS_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(draw_rows[0].keys()))
        w.writeheader()
        w.writerows(draw_rows)

    sens_rows: list[dict[str, Any]] = []
    bd_pos_map = {idx: j for j, idx in enumerate(bd_indices)}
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
            "overall_rank_p05_p95": f"{int(np.percentile(rk_vec, 5))}-{int(np.percentile(rk_vec, 95))}",
            "bd_top2_probability": round(float(np.mean(bd_rvec <= 2)), 4) if bd_rvec is not None else "",
            "bd_rank1_probability": round(float(np.mean(bd_rvec == 1)), 4) if bd_rvec is not None else "",
        })
    with DIRICHLET_SUMMARY_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(sens_rows[0].keys()))
        w.writeheader()
        w.writerows(sens_rows)

    # Leave-one-criterion-out (LOCO) sensitivity
    loco_rows: list[dict[str, Any]] = []
    for drop_i, drop_crit in enumerate(CRITERIA):
        w_loco = base_vec.copy()
        w_loco[drop_i] = 0.0
        w_loco /= w_loco.sum()
        s_loco = score_mat @ w_loco
        bd_order = sorted(bd_indices, key=lambda idx: (-s_loco[idx], cids[idx]))
        loco_rows.append({
            "dropped_criterion": drop_crit,
            "bd_rank_1": cids[bd_order[0]],
            "bd_rank_2": cids[bd_order[1]],
            "bd_rank_3": cids[bd_order[2]],
            "top1_score": round(float(s_loco[bd_order[0]]), 4),
            "top2_score": round(float(s_loco[bd_order[1]]), 4),
        })
    with LOCO_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(loco_rows[0].keys()))
        w.writeheader()
        w.writerows(loco_rows)

    # Sequence-gap sequencing priorities for excluded L3 and L4 candidates (sorted by anticancer grade + sugar evidence)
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
    with SEQ_GAP_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(gap_rows[0].keys()))
        w.writeheader()
        w.writerows(gap_rows)

    print(
        f"Top 3 BD candidates={[r['candidate_id'] for r in bd_only[:3]]}; "
        f"Top 3 overall={[r['candidate_id'] for r in scored[:3]]}; {len(gap_rows)} seq-gap priorities -> {SCORES_CSV}"
    )


if __name__ == "__main__":
    main()
