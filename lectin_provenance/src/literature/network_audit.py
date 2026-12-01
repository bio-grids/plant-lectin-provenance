"""Quantify author-network concentration and self-citation in Bangladeshi EAC lectin papers.

Usage: python -m lectin_provenance.src.literature.network_audit
Queries Europe PMC for (a) all lectin papers by the network author named in configs/network_audit.yaml and (b) all Bangladeshi
Ehrlich ascites carcinoma lectin papers, stores the raw responses with SHA-256, and computes
concentration and self-citation metrics over the registry's citation edges.
"""

from __future__ import annotations

import json
from urllib.parse import urlencode

from lectin_provenance.src.io_utils import STUDY_ROOT, REPO_ROOT, TABLES_DIR, load_yaml, now_dhaka
from lectin_provenance.src.literature.sources import load_manifest, load_papers
from workflows.literature.fetch_fulltext import DOWNLOAD_ROOT, EPMC, http_get, sha256_bytes, summarize

_CFG = load_yaml(STUDY_ROOT / "configs" / "network_audit.yaml")   # supplied with the data archive
NETWORK_AUTHOR = _CFG["network_author"]
QUERIES = {
    "network_author_lectin": f'(AUTH:"{NETWORK_AUTHOR}") AND AFF:"{_CFG["network_affiliation"]}" AND (lectin OR agglutinin)',
    "bd_eac_lectin": '(lectin OR agglutinin) AND (Ehrlich OR EAC) AND AFF:"Bangladesh"',
}
OUTPUT_PATH = TABLES_DIR / "eac_network_bias.json"


def run_query(name: str, query: str, folder) -> tuple[list[dict], dict]:
    url = f"{EPMC}/search?" + urlencode({"query": query, "format": "json", "resultType": "core", "pageSize": 200})
    body = http_get(url)
    (folder / f"network_{name}.json").write_bytes(body)
    records = json.loads(body)["resultList"]["result"]
    return [summarize(r) for r in records], {"query": query, "url": url, "sha256": sha256_bytes(body), "hits": len(records)}


def has_network_author(authors: list[str]) -> bool:
    return NETWORK_AUTHOR in authors


def is_eac_lectin_paper(record: dict) -> bool:
    """Primary Ehrlich-carcinoma lectin report: lectin or agglutinin in the title, Ehrlich in title or abstract."""
    title = record["title"].lower()
    text = title + " " + record["abstract"].lower()
    return bool(
        record["pmid"]
        and ("lectin" in title or "agglutinin" in title)
        and "ehrlich" in text
        and not any(word in title for word in ("corrigendum", "withdrawn", "review", "update"))
    )


def audit() -> dict:
    manifest = load_manifest()
    folder = DOWNLOAD_ROOT / manifest["snapshot"]
    results, provenance = {}, {}
    for name, query in QUERIES.items():
        results[name], provenance[name] = run_query(name, query, folder)
    network_pmids = {r["pmid"] for r in results["network_author_lectin"] if r["pmid"] and has_network_author(r["authors"])}
    eac = [r for r in results["bd_eac_lectin"] if is_eac_lectin_paper(r)]
    eac_network = [r for r in eac if has_network_author(r["authors"])]

    papers = load_papers()
    registry_network = {pmid for pmid, p in papers.items() if has_network_author(p["meta"]["authors"])}
    per_paper = []
    for pmid in sorted(registry_network):
        refs = set(papers[pmid]["edges"].get("references", []))
        cited_by = set(papers[pmid]["edges"].get("citations", []))
        per_paper.append({
            "pmid": pmid,
            "references": len(refs),
            "references_to_network_papers": len(refs & network_pmids),
            "self_citation_share": round(len(refs & network_pmids) / len(refs), 4) if refs else None,
            "citations_received": len(cited_by),
            "citations_from_network_papers": len(cited_by & network_pmids),
        })
    total_refs = sum(p["references"] for p in per_paper)
    total_self = sum(p["references_to_network_papers"] for p in per_paper)
    return {
        "audited_at": now_dhaka().isoformat(timespec="seconds"),
        "network_author": NETWORK_AUTHOR,
        "queries": provenance,
        "network_lectin_papers": len(network_pmids),
        "bd_eac_lectin_papers": len(eac),
        "bd_eac_lectin_papers_with_network_author": len(eac_network),
        "bd_eac_network_share": round(len(eac_network) / len(eac), 4) if eac else None,
        "registry_papers_with_network_author": len(registry_network),
        "registry_candidate_papers": len(papers),
        "aggregate_self_citation_share": round(total_self / total_refs, 4) if total_refs else None,
        "per_paper": per_paper,
        "network_pmids": sorted(network_pmids),
        "bd_eac_lectin_pmids": sorted(r["pmid"] for r in eac),
    }


def main() -> None:
    result = audit()
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print({k: v for k, v in result.items() if not isinstance(v, (list, dict))})


if __name__ == "__main__":
    main()
