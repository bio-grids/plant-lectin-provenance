"""Freeze bd_lectin_literature_registry.parquet with the citation graph and network-bias metrics.

Usage: python -m lectin_provenance.src.literature.freeze_registry
"""

from __future__ import annotations

import json

import pandas as pd

from lectin_provenance.src.io_utils import STUDY_ROOT, REPO_ROOT, TABLES_DIR, LIT_DIR, now_dhaka
from lectin_provenance.src.literature.build_dossiers import DOSSIERS_PATH, PAPERS_PATH
from lectin_provenance.src.literature.extract_evidence import EVIDENCE_PATH
from lectin_provenance.src.literature.grade_evidence import GRADES_PATH
from lectin_provenance.src.literature.network_audit import OUTPUT_PATH as NETWORK_PATH
from lectin_provenance.src.literature.reconcile_anomalies import OUTPUT as ANOMALY_PATH
from lectin_provenance.src.literature.sources import load_papers
from workflows.common.manifest import sha256_file

REGISTRY_PATH = LIT_DIR / "bd_lectin_literature_registry.parquet"
GRAPH_PATH = LIT_DIR / "bd_lectin_citation_graph.csv"
GATE_PATH = TABLES_DIR / "registry_manifest.json"
FILES_TO_HASH = [
    "lectin_provenance/configs/candidate_species.yaml",
    "lectin_provenance/configs/extraction.yaml",
    "lectin_provenance/configs/grading.yaml",
    "lectin_provenance/data/literature/extractor_reference_annotations.yaml",
    "lectin_provenance/outputs/tables/extractor_validation.json",
    "lectin_provenance/outputs/tables/bd_lectin_evidence.csv",
    "lectin_provenance/outputs/tables/anticancer_grades.csv",
    "lectin_provenance/outputs/tables/bd_lectin_dossiers.csv",
    "lectin_provenance/outputs/tables/bd_lectin_papers.csv",
    "lectin_provenance/outputs/tables/literature_anomaly_reconciliation.csv",
    "lectin_provenance/outputs/tables/eac_network_bias.json",
    "lectin_provenance/data/literature/literature_snapshot_manifest.json",
]


def aggregate_evidence(evidence: pd.DataFrame) -> pd.DataFrame:
    validated = evidence[evidence["field_validated"]]
    rows = []
    for pmid, group in validated.groupby("pmid"):
        def values(field: str) -> str:
            return ";".join(sorted(group.loc[group["field"] == field, "value"].dropna().astype(str).unique(), key=lambda v: (len(v), v)))
        rows.append({
            "pmid": pmid,
            "mw_kda": values("mw_kda"),
            "inhibitory_sugars": values("inhibitory_sugar"),
            "cell_lines": values("cell_line"),
            "growth_inhibition_pct": values("growth_inhibition_pct"),
            "potency": ";".join(sorted({f"{v}{u}" for v, u in zip(
                group.loc[group["field"] == "potency", "value"], group.loc[group["field"] == "potency", "unit"])})),
            "in_vivo": bool((group["field"] == "in_vivo").any()),
            "mechanism": bool((group["field"] == "mechanism").any()),
        })
    return pd.DataFrame(rows)


def citation_graph(papers: dict, network: dict) -> pd.DataFrame:
    nodes = set(papers) | set(network["network_pmids"]) | set(network["bd_eac_lectin_pmids"])
    edges = []
    for pmid, paper in papers.items():
        for target in paper["edges"].get("references", []):
            if target in nodes:
                edges.append({"source": pmid, "target": target})
        for source in paper["edges"].get("citations", []):
            if source in nodes:
                edges.append({"source": source, "target": pmid})
    frame = pd.DataFrame(edges).drop_duplicates().sort_values(["source", "target"]).reset_index(drop=True)
    network_set = set(network["network_pmids"])
    frame["source_in_network"] = frame["source"].isin(network_set)
    frame["target_in_network"] = frame["target"].isin(network_set)
    return frame


def main() -> None:
    papers_table = pd.read_csv(PAPERS_PATH, dtype={"pmid": str})
    evidence = pd.read_csv(EVIDENCE_PATH, dtype={"pmid": str})
    network = json.loads(NETWORK_PATH.read_text(encoding="utf-8"))
    registry = papers_table.merge(aggregate_evidence(evidence), on="pmid", how="left")
    graph = citation_graph(load_papers(), network)
    graph.to_csv(GRAPH_PATH, index=False)
    registry["in_degree_registry_graph"] = registry["pmid"].map(graph["target"].value_counts()).fillna(0).astype(int)
    registry["out_degree_registry_graph"] = registry["pmid"].map(graph["source"].value_counts()).fillna(0).astype(int)
    registry.to_parquet(REGISTRY_PATH, index=False)

    gate = {
        "gate": "registry_freeze",
        "frozen_at": now_dhaka().isoformat(timespec="seconds"),
        "registry": REGISTRY_PATH.relative_to(REPO_ROOT).as_posix(),
        "registry_sha256": sha256_file(REGISTRY_PATH),
        "registry_rows": int(len(registry)),
        "candidate_dossiers": int(len(pd.read_csv(DOSSIERS_PATH))),
        "citation_graph": GRAPH_PATH.relative_to(REPO_ROOT).as_posix(),
        "citation_graph_sha256": sha256_file(GRAPH_PATH),
        "citation_graph_edges": int(len(graph)),
        "network_bias": {k: network[k] for k in (
            "network_author", "bd_eac_lectin_papers", "bd_eac_lectin_papers_with_network_author",
            "bd_eac_network_share", "aggregate_self_citation_share")},
        "grade_counts": pd.read_csv(GRADES_PATH)["grade"].value_counts().sort_index().to_dict(),
        "anomalies_reconciled": int(len(pd.read_csv(ANOMALY_PATH))),
        "input_hashes": {path: sha256_file(REPO_ROOT / path) for path in FILES_TO_HASH},
    }
    GATE_PATH.write_text(json.dumps(gate, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in gate.items() if k != "input_hashes"}, indent=2))


if __name__ == "__main__":
    main()
