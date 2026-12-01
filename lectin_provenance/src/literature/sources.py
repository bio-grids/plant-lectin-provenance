"""Load the fetched literature snapshot (metadata, abstract and open-access full-text sections)."""

from __future__ import annotations

import json
from typing import Any

from lectin_provenance.src.io_utils import REPO_ROOT, load_yaml
from workflows.literature.fetch_fulltext import DOWNLOAD_ROOT, summarize
from workflows.literature.quote_extractor import Section, abstract_sections, jats_sections


def load_manifest() -> dict[str, Any]:
    config = load_yaml(REPO_ROOT / "lectin_provenance" / "configs" / "candidate_species.yaml")
    return json.loads((REPO_ROOT / config["manifest"]).read_text(encoding="utf-8"))


def load_papers() -> dict[str, dict[str, Any]]:
    """Return papers keyed by PMID with metadata summary, fetch record and text sections."""
    manifest = load_manifest()
    folder = DOWNLOAD_ROOT / manifest["snapshot"]
    papers: dict[str, dict[str, Any]] = {}
    for record in manifest["records"]:
        core = json.loads((folder / record["metadata_file"]["file"]).read_text(encoding="utf-8"))
        meta = summarize(core)
        sections: list[Section] = abstract_sections(meta["abstract"])
        full_text = record["full_text"]
        if full_text["status"] == "open_access_xml":
            sections = sections + [
                section for section in jats_sections((folder / full_text["file"]).read_bytes())
                if section.locator != "abstract"
            ]
        edges = json.loads((folder / record["edges_file"]["file"]).read_text(encoding="utf-8")) if "edges_file" in record else {}
        papers[meta["pmid"]] = {
            "key": record["key"],
            "meta": meta,
            "record": record,
            "sections": sections,
            "abstract_sections": abstract_sections(meta["abstract"]),
            "edges": edges,
        }
    return papers
