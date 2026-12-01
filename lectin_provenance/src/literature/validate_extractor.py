"""Validate the quote-anchored extractor against the manual gold-standard table.

Usage: python -m lectin_provenance.src.literature.validate_extractor
"""

from __future__ import annotations

import json
from typing import Any

import pandas as pd

from lectin_provenance.src.io_utils import STUDY_ROOT, REPO_ROOT, TABLES_DIR, load_yaml, now_dhaka
from lectin_provenance.src.literature.sources import load_papers
from workflows.common.manifest import sha256_file
from workflows.literature.quote_extractor import (
    extract_sections,
    normalize_term,
    normalize_unit,
    verify_evidence,
)

CONFIG_PATH = STUDY_ROOT / "configs" / "extraction.yaml"
BOOL_FIELDS = ("in_vivo", "mechanism", "sugar_blocking")
SET_FIELDS = ("mw_kda", "inhibitory_sugar", "cell_line", "growth_inhibition_pct", "potency")
GOLD_KEYS = {
    "mw_kda": "mw_kda",
    "inhibitory_sugar": "inhibitory_sugars",
    "cell_line": "cell_lines",
    "growth_inhibition_pct": "growth_inhibition_pct",
    "potency": "potency",
}


def gold_set(field: str, values: list) -> set:
    if field in ("mw_kda", "growth_inhibition_pct"):
        return {round(float(v), 4) for v in values}
    if field == "potency":
        out = set()
        for item in values:
            number, unit = str(item).split(" ", 1)
            out.add((round(float(number), 4), normalize_unit(unit)))
        return out
    return {normalize_term(str(v)) for v in values}


def extracted_set(field: str, records: list[dict]) -> set:
    rows = [r for r in records if r["field"] == field]
    if field in ("mw_kda", "growth_inhibition_pct"):
        return {round(float(r["value"]), 4) for r in rows}
    if field == "potency":
        return {(round(float(r["value"]), 4), normalize_unit(r["unit"])) for r in rows}
    return {normalize_term(str(r["value"])) for r in rows}


def prf(tp: int, fp: int, fn: int) -> dict[str, float]:
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * precision * recall / (precision + recall) if precision and recall else float("nan")
    return {"precision": precision, "recall": recall, "f1": f1}


def validate() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    config = load_yaml(CONFIG_PATH)
    gold = load_yaml(REPO_ROOT / config["gold_standard"])["papers"]
    papers = load_papers()
    counts = {field: {"tp": 0, "fp": 0, "fn": 0} for field in config["fields"]}
    unit_hits, unit_total = 0, 0
    detail, quote_errors = [], []
    for entry in gold:
        paper = papers[entry["pmid"]]
        sections = paper["abstract_sections"]
        records = extract_sections(sections, paper["key"])
        quote_errors.extend(verify_evidence(records, sections))
        for field in SET_FIELDS:
            expected = gold_set(field, entry[GOLD_KEYS[field]])
            found = extracted_set(field, records)
            tp, fp, fn = len(expected & found), len(found - expected), len(expected - found)
            counts[field]["tp"] += tp
            counts[field]["fp"] += fp
            counts[field]["fn"] += fn
            if field == "potency":
                gold_numbers = {number for number, _ in expected}
                found_numbers = {number for number, _ in found}
                unit_total += len(gold_numbers & found_numbers)
                unit_hits += sum(1 for pair in expected & found if pair[0] in found_numbers)
            if fp or fn:
                detail.append({
                    "pmid": entry["pmid"], "group": entry["group"], "field": field,
                    "false_positives": sorted(map(str, found - expected)),
                    "false_negatives": sorted(map(str, expected - found)),
                })
        for field in BOOL_FIELDS:
            predicted = any(r["field"] == field for r in records)
            counts[field]["tp"] += int(predicted and entry[field])
            counts[field]["fp"] += int(predicted and not entry[field])
            counts[field]["fn"] += int(entry[field] and not predicted)
            if predicted != entry[field]:
                detail.append({"pmid": entry["pmid"], "group": entry["group"], "field": field,
                               "false_positives": [str(predicted)] if predicted else [],
                               "false_negatives": ["True"] if entry[field] else []})
    acceptance = config["acceptance"]
    rows = []
    for field, c in counts.items():
        metrics = prf(c["tp"], c["fp"], c["fn"])
        unit_accuracy = unit_hits / unit_total if field == "potency" and unit_total else 1.0
        accepted = (
            metrics["precision"] >= acceptance["min_precision"]
            and metrics["recall"] >= acceptance["min_recall"]
            and unit_accuracy >= acceptance["numeric_unit_accuracy_min"]
        )
        rows.append({"field": field, **c, **{k: round(v, 4) for k, v in metrics.items()},
                     "numeric_unit_accuracy": round(unit_accuracy, 4), "accepted": bool(accepted)})
    summary = pd.DataFrame(rows)
    summary_json = {
        "validated_at": now_dhaka().isoformat(timespec="seconds"),
        "gold_papers": len(gold),
        "gold_review_status": load_yaml(REPO_ROOT / config["gold_standard"])["review_status"],
        "gold_sha256": sha256_file(REPO_ROOT / config["gold_standard"]),
        "config_sha256": sha256_file(CONFIG_PATH),
        "quote_verification_errors": quote_errors,
        "accepted_fields": [r["field"] for r in rows if r["accepted"]],
        "unverified_fields": [r["field"] for r in rows if not r["accepted"]],
        "thresholds": acceptance,
    }
    return summary, pd.DataFrame(detail), summary_json


def main() -> None:
    summary, detail, summary_json = validate()
    if summary_json["gold_papers"] < load_yaml(CONFIG_PATH)["min_gold_papers"]:
        raise SystemExit("Gold standard has fewer papers than required")
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    summary.to_csv(TABLES_DIR / "extractor_validation_summary.csv", index=False)
    detail.to_csv(TABLES_DIR / "extractor_validation_errors.csv", index=False)
    (TABLES_DIR / "extractor_validation.json").write_text(json.dumps(summary_json, indent=2) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))
    print(f"accepted: {summary_json['accepted_fields']}  unverified: {summary_json['unverified_fields']}")
    print(f"quote errors: {len(summary_json['quote_verification_errors'])}")


if __name__ == "__main__":
    main()
