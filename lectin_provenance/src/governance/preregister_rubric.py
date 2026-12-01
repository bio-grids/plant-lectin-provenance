"""Validate and hash-register the selection rubric before any candidate is scored.

Usage: python -m lectin_provenance.src.governance.preregister_rubric
"""

from __future__ import annotations

import json
import math

from lectin_provenance.src.io_utils import STUDY_ROOT, REPO_ROOT, TABLES_DIR, load_yaml, now_dhaka
from workflows.common.manifest import sha256_file

RUBRIC_PATH = STUDY_ROOT / "configs" / "selection_rubric.yaml"
REGISTRATION_PATH = TABLES_DIR / "rubric_preregistration.json"
EXPECTED_WEIGHTS = {
    "identity": 0.25,
    "structure": 0.20,
    "glycan_evidence": 0.20,
    "anticancer_evidence": 0.20,
    "crd_pocket_feasibility": 0.15,
}
SCORE_OUTPUT_PATTERNS = ("candidate_scores*", "rubric_scores*", "candidate_ranking*")


def validate_rubric(rubric: dict) -> list[str]:
    """Return rubric violations (empty when valid)."""
    errors: list[str] = []
    criteria = rubric.get("criteria", {})
    if set(criteria) != set(EXPECTED_WEIGHTS):
        errors.append(f"criteria must be {sorted(EXPECTED_WEIGHTS)}, got {sorted(criteria)}")
    for name, expected in EXPECTED_WEIGHTS.items():
        weight = criteria.get(name, {}).get("weight")
        if weight is None or not math.isclose(weight, expected, abs_tol=1e-12):
            errors.append(f"{name} weight must be {expected}, got {weight}")
    if not math.isclose(sum(c.get("weight", 0) for c in criteria.values()), 1.0, abs_tol=1e-9):
        errors.append("weights must sum to 1.0")
    for name, spec in criteria.items():
        scale = spec.get("scale", {})
        if scale and any(not 0.0 <= value <= 1.0 for value in scale.values()):
            errors.append(f"{name} scale values must lie in [0, 1]")
    if not rubric.get("exclusion_criteria"):
        errors.append("exclusion_criteria are required")
    sensitivity = rubric.get("sensitivity", {})
    if sensitivity.get("dirichlet_draws") != 1000:
        errors.append("sensitivity.dirichlet_draws must be 1000")
    return errors


def existing_score_outputs() -> list[str]:
    return sorted(
        path.relative_to(REPO_ROOT).as_posix()
        for pattern in SCORE_OUTPUT_PATTERNS
        for path in TABLES_DIR.glob(pattern)
    )


def main() -> None:
    rubric = load_yaml(RUBRIC_PATH)
    errors = validate_rubric(rubric)
    if errors:
        raise SystemExit("Invalid rubric: " + "; ".join(errors))
    scored = existing_score_outputs()
    if scored:
        raise SystemExit(f"Refusing to pre-register after scoring outputs exist: {scored}")
    record = {
        "registered_at": now_dhaka().isoformat(timespec="seconds"),
        "rubric": RUBRIC_PATH.relative_to(REPO_ROOT).as_posix(),
        "rubric_sha256": sha256_file(RUBRIC_PATH),
        "weights": {name: spec["weight"] for name, spec in rubric["criteria"].items()},
        "exclusion_criteria": [item["id"] for item in rubric["exclusion_criteria"]],
        "scoring_outputs_present_at_registration": scored,
    }
    if REGISTRATION_PATH.exists():
        previous = json.loads(REGISTRATION_PATH.read_text(encoding="utf-8"))
        if previous["rubric_sha256"] != record["rubric_sha256"]:
            raise SystemExit("Rubric changed after pre-registration; create a new rubric version instead")
        print(f"Already registered at {previous['registered_at']}")
        return
    REGISTRATION_PATH.parent.mkdir(parents=True, exist_ok=True)
    REGISTRATION_PATH.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print(f"Registered rubric {record['rubric_sha256'][:12]} -> {REGISTRATION_PATH}")


if __name__ == "__main__":
    main()
