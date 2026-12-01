"""Retrieve metadata, citation edges and open-access full texts for all candidate references.

Usage: python -m lectin_provenance.src.literature.fetch_sources
Delegates to the shared ``workflows.literature.fetch_fulltext`` collector.
"""

from __future__ import annotations

import json

from lectin_provenance.src.io_utils import STUDY_ROOT, REPO_ROOT, load_yaml
from workflows.literature.fetch_fulltext import collect


def source_records(config: dict) -> list[dict]:
    """Flatten candidate, network and validation references into collector records."""
    records, seen = [], set()
    for candidate in config["candidates"]:
        for ref in candidate["references"]:
            if ref["key"] not in seen:
                seen.add(ref["key"])
                records.append(dict(ref))
    for ref in config.get("network_records", []) + config.get("excluded_records", []) + config.get("validation_records", []):
        if ref["key"] not in seen:
            seen.add(ref["key"])
            records.append(dict(ref))
    return records


def main() -> None:
    config = load_yaml(STUDY_ROOT / "configs" / "candidate_species.yaml")
    manifest = collect({"snapshot": config["snapshot"], "records": source_records(config)})
    target = REPO_ROOT / config["manifest"]
    target.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    open_text = sum(r["full_text"]["status"] == "open_access_xml" for r in manifest["records"])
    print(f"{len(manifest['records'])} records, {open_text} open-access full texts -> {target}")


if __name__ == "__main__":
    main()
