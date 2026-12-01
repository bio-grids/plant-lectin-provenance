"""Build candidate lectin dossiers and the per-paper literature table.

Usage: python -m lectin_provenance.src.literature.build_dossiers
Outputs: data/literature/dossiers/<id>.yaml, outputs/tables/bd_lectin_dossiers.csv and
outputs/tables/bd_lectin_papers.csv.
"""

from __future__ import annotations

import pandas as pd
import yaml

from lectin_provenance.src.io_utils import LIT_DIR, STUDY_ROOT, REPO_ROOT, TABLES_DIR, load_yaml
from lectin_provenance.src.literature.extract_evidence import EVIDENCE_PATH
from lectin_provenance.src.literature.grade_evidence import GRADES_PATH
from lectin_provenance.src.literature.network_audit import NETWORK_AUTHOR
from lectin_provenance.src.literature.sources import load_papers

DOSSIER_DIR = LIT_DIR / "dossiers"
DOSSIERS_PATH = TABLES_DIR / "bd_lectin_dossiers.csv"
PAPERS_PATH = TABLES_DIR / "bd_lectin_papers.csv"


def distinct(evidence: pd.DataFrame, field: str) -> list:
    values = evidence.loc[evidence["field"] == field, "value"].dropna().astype(str).unique().tolist()
    return sorted(values, key=lambda v: (len(v), v))


def build() -> tuple[pd.DataFrame, pd.DataFrame]:
    config = load_yaml(STUDY_ROOT / "configs" / "candidate_species.yaml")
    excluded = {ref["key"]: ref["reason"] for ref in config.get("excluded_records", [])}
    papers = load_papers()
    evidence = pd.read_csv(EVIDENCE_PATH, dtype={"pmid": str})
    grades = pd.read_csv(GRADES_PATH).set_index("candidate_id")
    DOSSIER_DIR.mkdir(parents=True, exist_ok=True)

    dossier_rows, paper_rows = [], []
    for candidate in config["candidates"]:
        mine_papers = [papers[pmid] for pmid in
                       [next(p for p, v in papers.items() if v["key"] == ref["key"]) for ref in candidate["references"]]]
        mine_evidence = evidence[evidence["candidate_id"] == candidate["id"]]
        validated = mine_evidence[mine_evidence["field_validated"]]
        grade = grades.loc[candidate["id"]]
        dossier = {
            "id": candidate["id"],
            "species": candidate["species"],
            "synonym": candidate.get("synonym"),
            "lectin": candidate["lectin"],
            "role": candidate["role"],
            "plan_hints_unverified": candidate.get("plan_hints", {}),
            "references": [
                {
                    "pmid": p["meta"]["pmid"], "doi": p["meta"]["doi"], "pmcid": p["meta"]["pmcid"],
                    "year": p["meta"]["year"], "journal": p["meta"]["journal"], "title": p["meta"]["title"],
                    "bangladesh_affiliation": p["meta"]["bangladesh_affiliation"],
                    "network_author_present": NETWORK_AUTHOR in p["meta"]["authors"],
                    "full_text": p["record"]["full_text"]["status"],
                    "retrieval_sha256": p["record"]["metadata_file"]["sha256"],
                }
                for p in mine_papers
            ],
            "reported_molecular_mass_kda": distinct(validated, "mw_kda"),
            "reported_inhibitory_sugars": distinct(validated, "inhibitory_sugar"),
            "reported_cancer_models": grade["positive_models"].split(";") if isinstance(grade["positive_models"], str) else [],
            "anticancer_grade": grade["grade"],
            "anticancer_rationale": grade["rationale"],
            "single_network": bool(grade["single_network"]),
            "identity_level": None,
            "identity_note": "Assigned after sequence provenance.",
        }
        (DOSSIER_DIR / f"{candidate['id']}.yaml").write_text(
            yaml.safe_dump(dossier, sort_keys=False, allow_unicode=True), encoding="utf-8")
        dossier_rows.append({
            "candidate_id": candidate["id"], "species": candidate["species"], "lectin": candidate["lectin"],
            "role": candidate["role"], "n_references": len(mine_papers),
            "bangladesh_affiliated_papers": sum(p["meta"]["bangladesh_affiliation"] for p in mine_papers),
            "open_access_full_texts": sum(p["record"]["full_text"]["status"] == "open_access_xml" for p in mine_papers),
            "mw_kda": ";".join(distinct(validated, "mw_kda")),
            "inhibitory_sugars": ";".join(distinct(validated, "inhibitory_sugar")),
            "anticancer_grade": grade["grade"], "single_network": bool(grade["single_network"]),
        })

    candidate_by_key = {ref["key"]: candidate["id"] for candidate in config["candidates"] for ref in candidate["references"]}
    for pmid, paper in papers.items():
        meta, key = paper["meta"], paper["key"]
        counts = evidence[evidence["pmid"] == pmid]["field"].value_counts().to_dict()
        paper_rows.append({
            "pmid": pmid, "paper_key": key, "candidate_id": candidate_by_key.get(key, ""),
            "registry_group": "candidate" if key in candidate_by_key else ("excluded" if key in excluded else "support"),
            "exclusion_reason": excluded.get(key, ""),
            "doi": meta["doi"], "pmcid": meta["pmcid"], "year": meta["year"], "journal": meta["journal"],
            "title": meta["title"], "authors": "; ".join(meta["authors"]),
            "bangladesh_affiliation": meta["bangladesh_affiliation"],
            "network_author_present": NETWORK_AUTHOR in meta["authors"],
            "full_text_status": paper["record"]["full_text"]["status"],
            "license": paper["record"]["full_text"].get("license") or meta["license"] or "",
            "references": len(paper["edges"].get("references", [])),
            "citations": len(paper["edges"].get("citations", [])),
            "evidence_rows": int(sum(counts.values())),
            "retrieval_sha256": paper["record"]["metadata_file"]["sha256"],
        })
    return pd.DataFrame(dossier_rows), pd.DataFrame(paper_rows)


def main() -> None:
    dossiers, papers = build()
    dossiers.to_csv(DOSSIERS_PATH, index=False)
    papers.to_csv(PAPERS_PATH, index=False)
    print(f"{len(dossiers)} dossiers, {len(papers)} papers -> {DOSSIERS_PATH.relative_to(REPO_ROOT)}")
    print(dossiers[["candidate_id", "role", "n_references", "mw_kda", "anticancer_grade"]].to_string(index=False))


if __name__ == "__main__":
    main()
