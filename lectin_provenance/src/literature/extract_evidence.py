"""Apply the quote-anchored extractor to every registry paper and write the evidence table.

Usage: python -m lectin_provenance.src.literature.extract_evidence
Output: outputs/tables/bd_lectin_evidence.csv (one row per verbatim-quoted value).
"""

from __future__ import annotations

import json

import pandas as pd

from lectin_provenance.src.io_utils import STUDY_ROOT, REPO_ROOT, TABLES_DIR, load_yaml
from lectin_provenance.src.literature.sources import load_papers
from workflows.literature.quote_extractor import extract_sections, verify_evidence

EVIDENCE_PATH = TABLES_DIR / "bd_lectin_evidence.csv"
VALIDATION_PATH = TABLES_DIR / "extractor_validation.json"


def accepted_fields() -> set[str]:
    if not VALIDATION_PATH.exists():
        raise SystemExit("Run validate_extractor first (its acceptance criteria must be met first)")
    return set(json.loads(VALIDATION_PATH.read_text(encoding="utf-8"))["accepted_fields"])


def build_evidence() -> pd.DataFrame:
    config = load_yaml(STUDY_ROOT / "configs" / "candidate_species.yaml")
    by_key = {ref["key"]: candidate["id"] for candidate in config["candidates"] for ref in candidate["references"]}
    papers = load_papers()
    accepted = accepted_fields()
    rows = []
    for pmid, paper in papers.items():
        if paper["key"] not in by_key:
            continue
        records = extract_sections(paper["sections"], paper["key"])
        errors = verify_evidence(records, paper["sections"])
        if errors:
            raise RuntimeError(f"Quote verification failed for {paper['key']}: {errors[:3]}")
        for record in records:
            from_abstract = record["locator"] == "abstract"
            rows.append({
                "candidate_id": by_key[paper["key"]],
                "pmid": pmid,
                "paper_key": paper["key"],
                "field": record["field"],
                "value": record["value"],
                "unit": record["unit"],
                "quote": record["quote"],
                "locator": record["locator"],
                "char_start": record["char_start"],
                "char_end": record["char_end"],
                "quote_sha256": record["quote_sha256"],
                "source_text": "abstract" if from_abstract else "open_access_full_text",
                "field_validated": record["field"] in accepted and from_abstract,
                "status": "verified_quote_validated_field" if record["field"] in accepted and from_abstract
                else "verified_quote_unvalidated_text_scope",
            })
    return pd.DataFrame(rows)


def main() -> None:
    frame = build_evidence()
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    frame.to_csv(EVIDENCE_PATH, index=False)
    print(f"{len(frame)} evidence rows from {frame['pmid'].nunique()} papers -> {EVIDENCE_PATH.relative_to(REPO_ROOT)}")
    print(frame.groupby(["source_text", "field"]).size().to_string())


if __name__ == "__main__":
    main()
