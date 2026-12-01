"""Enforce L1-L2 eligibility exclusion of L3/L4 candidates and freeze the sequence-stage manifest.

Usage: python -m lectin_provenance.src.sequences.freeze_sequence_gate
"""

from __future__ import annotations

import csv
import json
from typing import Any

from lectin_provenance.src.io_utils import REPO_ROOT, TABLES_DIR, now_dhaka
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV
from lectin_provenance.src.sequences.audit_constructs_and_risks import CONSTRUCT_AUDIT_CSV, PROCESSING_CSV
from lectin_provenance.src.sequences.blinded_negative_control import CONFUSION_CSV, METRICS_JSON, PLACEMENT_CSV
from lectin_provenance.src.sequences.build_reference_atlas import ATLAS_CSV, ATLAS_FASTA
from lectin_provenance.src.sequences.fetch_sequences import CANDIDATE_FASTA, MANIFEST_PATH, PROVENANCE_CSV
from lectin_provenance.src.sequences.run_phylogeny import MMSEQS_SUMMARY_CSV, PHYLO_SUMMARY_CSV
from workflows.common.manifest import sha256_file

SEQUENCE_GATE_PATH = TABLES_DIR / "sequence_manifest.json"

REQUIRED_FILES = [
    PROVENANCE_CSV,
    CANDIDATE_FASTA,
    MANIFEST_PATH,
    IDENTITY_CSV,
    ATLAS_CSV,
    ATLAS_FASTA,
    MMSEQS_SUMMARY_CSV,
    PHYLO_SUMMARY_CSV,
    METRICS_JSON,
    CONFUSION_CSV,
    PLACEMENT_CSV,
    CONSTRUCT_AUDIT_CSV,
    PROCESSING_CSV,
]


def main() -> None:
    with IDENTITY_CSV.open("r", encoding="utf-8") as h:
        ident_rows = list(csv.DictReader(h))

    eligible: list[str] = []
    excluded_l3_l4: list[dict[str, str]] = []
    level_counts: dict[str, int] = {"L1": 0, "L2": 0, "L3": 0, "L4": 0}

    for row in ident_rows:
        lvl = row["identity_level"]
        level_counts[lvl] = level_counts.get(lvl, 0) + 1
        is_elig = str(row["eligible_for_3d_modeling"]).lower() == "true"
        if lvl in {"L1", "L2"}:
            if not is_elig:
                raise AssertionError(f"{row['candidate_id']} is {lvl} but eligible_for_3d_modeling is False")
            eligible.append(row["candidate_id"])
        else:
            if is_elig:
                raise AssertionError(f"{row['candidate_id']} is {lvl} and must be excluded from 3D modeling")
            excluded_l3_l4.append({
                "candidate_id": row["candidate_id"],
                "species": row["species"],
                "lectin": row["lectin"],
                "identity_level": lvl,
                "flag": "sequence_gap_research_recommendation",
                "rationale": row["rationale"],
            })

    for path in REQUIRED_FILES:
        if not path.is_file():
            raise FileNotFoundError(f"Missing sequence-stage output: {path}")

    blinded = json.loads(METRICS_JSON.read_text(encoding="utf-8"))
    if not blinded.get("cluster_disjoint_50pct_verified"):
        raise AssertionError("Blinded control cluster disjointness must be verified before the sequence gate")

    gate: dict[str, Any] = {
        "gate": "sequence_gate",
        "frozen_at": now_dhaka().isoformat(timespec="seconds"),
        "identity_level_counts": level_counts,
        "eligible_for_3d_modeling": eligible,
        "eligible_count": len(eligible),
        "excluded_l3_l4_count": len(excluded_l3_l4),
        "sequence_gap_recommendations": excluded_l3_l4,
        "blinded_control_summary": {
            "mmseqs2_auroc_all": blinded["mmseqs2"]["binary_detection"]["all"]["auroc"],
            "mmseqs2_family_macro_f1": blinded["mmseqs2"]["positive_family_macro_f1"],
            "esm2_auroc_all": blinded["esm2_t33_650M"]["binary_detection"]["all"]["auroc"],
            "esm2_family_macro_f1": blinded["esm2_t33_650M"]["positive_family_macro_f1"],
        },
        "artifact_hashes": {p.relative_to(REPO_ROOT).as_posix(): sha256_file(p) for p in REQUIRED_FILES},
    }
    SEQUENCE_GATE_PATH.write_text(json.dumps(gate, indent=2) + "\n", encoding="utf-8")
    print(f"frozen -> {SEQUENCE_GATE_PATH} (eligible={len(eligible)} {eligible}; excluded={len(excluded_l3_l4)})")


if __name__ == "__main__":
    main()
