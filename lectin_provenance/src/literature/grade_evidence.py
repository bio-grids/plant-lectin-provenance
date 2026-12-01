"""Assign audited Anticancer Evidence Grades (A-D) from validated, quote-anchored evidence.

Usage: python -m lectin_provenance.src.literature.grade_evidence
"""

from __future__ import annotations

import re

import pandas as pd

from lectin_provenance.src.io_utils import STUDY_ROOT, REPO_ROOT, TABLES_DIR, load_yaml
from lectin_provenance.src.literature.extract_evidence import EVIDENCE_PATH
from lectin_provenance.src.literature.network_audit import NETWORK_AUTHOR
from lectin_provenance.src.literature.sources import load_papers
from workflows.literature.quote_extractor import normalize_term

GRADES_PATH = TABLES_DIR / "anticancer_grades.csv"


def positive_models(evidence: pd.DataFrame, negation: re.Pattern) -> set[str]:
    """Cancer models named in sentences that also report a growth-inhibition percentage, minus negated mentions."""
    models: set[str] = set()
    for _, group in evidence[evidence["field"].isin(["growth_inhibition_pct", "cell_line"])].groupby("quote_sha256"):
        if "growth_inhibition_pct" not in set(group["field"]):
            continue
        quote = group["quote"].iloc[0]
        for value in group.loc[group["field"] == "cell_line", "value"].astype(str).unique():
            position = quote.lower().find(value.lower())
            if position >= 0 and negation.search(quote[:position]):
                continue
            models.add(normalize_term(value))
    return models


def compute_flags(rows: pd.DataFrame, negation: re.Pattern) -> dict[str, bool]:
    validated = rows[rows["field_validated"]]
    models = positive_models(validated, negation)
    flags = {
        "any_growth_inhibition": bool(models) or bool((validated["field"] == "growth_inhibition_pct").any()),
        "multi_model": len(models) >= 2,
        "in_vivo": bool((validated["field"] == "in_vivo").any()),
        "mechanism": bool((validated["field"] == "mechanism").any()),
        "sugar_blocking_full_text": bool(
            ((rows["field"] == "sugar_blocking") & (rows["source_text"] == "open_access_full_text")).any()
        ),
    }
    flags["multi_model_or_in_vivo"] = flags["multi_model"] or flags["in_vivo"]
    flags["_models"] = sorted(models)
    return flags


def grade_from_rules(flags: dict[str, bool], rules: list[dict]) -> str:
    for rule in rules:
        if all(flags[name] for name in rule["require"]):
            return rule["grade"]
    raise RuntimeError("Grading rules must end with an unconditional rule")


def build_grades() -> pd.DataFrame:
    config = load_yaml(STUDY_ROOT / "configs" / "grading.yaml")
    candidates = load_yaml(STUDY_ROOT / "configs" / "candidate_species.yaml")["candidates"]
    negation = re.compile(config["negation_pattern"])
    evidence = pd.read_csv(EVIDENCE_PATH, dtype={"pmid": str})
    papers = load_papers()
    rows = []
    for candidate in candidates:
        mine = evidence[evidence["candidate_id"] == candidate["id"]]
        flags = compute_flags(mine, negation) if len(mine) else {
            "any_growth_inhibition": False, "multi_model": False, "in_vivo": False, "mechanism": False,
            "sugar_blocking_full_text": False, "multi_model_or_in_vivo": False, "_models": [],
        }
        anticancer_pmids = sorted(set(mine.loc[mine["field"] == "growth_inhibition_pct", "pmid"]))
        single_network = bool(anticancer_pmids) and all(
            NETWORK_AUTHOR in papers[pmid]["meta"]["authors"] for pmid in anticancer_pmids
        )
        grade = grade_from_rules(flags, config["rules"])
        rows.append({
            "candidate_id": candidate["id"],
            "lectin": candidate["lectin"],
            "species": candidate["species"],
            "grade": grade,
            **{name: flags[name] for name in config["flags"]},
            "positive_models": ";".join(flags["_models"]),
            "anticancer_pmids": ";".join(anticancer_pmids),
            "single_network": single_network,
            "rationale": f"{grade}: " + ", ".join(name for name in config["flags"] if flags[name]) if grade != "D"
            else "D: no cancer-cell growth inhibition evidence in the registry papers",
        })
    return pd.DataFrame(rows)


def main() -> None:
    frame = build_grades()
    frame.to_csv(GRADES_PATH, index=False)
    print(f"-> {GRADES_PATH.relative_to(REPO_ROOT)}")
    print(frame[["candidate_id", "grade", "positive_models", "single_network"]].to_string(index=False))


if __name__ == "__main__":
    main()
