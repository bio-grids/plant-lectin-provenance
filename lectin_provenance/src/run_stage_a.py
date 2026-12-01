"""Run the literature stage (rubric registration, source retrieval, extraction, grading, dossiers) in dependency order.

Usage (inside firesimulations/md-analysis:2.11.0-r1, network required for the fetch steps):
    python -m lectin_provenance.src.run_stage_a
"""

from __future__ import annotations

import importlib

STEPS = [
    "lectin_provenance.src.governance.preregister_rubric",
    "lectin_provenance.src.literature.fetch_sources",
    "lectin_provenance.src.literature.validate_extractor",
    "lectin_provenance.src.literature.extract_evidence",
    "lectin_provenance.src.literature.network_audit",
    "lectin_provenance.src.literature.grade_evidence",
    "lectin_provenance.src.literature.reconcile_anomalies",
    "lectin_provenance.src.literature.build_dossiers",
    "lectin_provenance.src.literature.freeze_registry",
]


def main() -> None:
    for module in STEPS:
        print(f"=== {module}")
        importlib.import_module(module).main()


if __name__ == "__main__":
    main()
