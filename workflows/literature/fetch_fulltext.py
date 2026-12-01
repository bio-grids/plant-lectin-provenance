"""Fetch Europe PMC metadata, citation edges and open-access full texts with SHA-256 provenance.

Usage: python -m workflows.literature.fetch_fulltext <sources.yaml>

The YAML file defines ``snapshot`` (folder name), ``manifest`` (repo-relative JSON path) and
``records`` (a list with ``key`` plus one of ``pmid``, ``pmcid`` or ``doi``). Downloaded files go to
``lectin_provenance/data/downloads/literature/<snapshot>/`` (kept out of Git). Only articles flagged open access by
Europe PMC have full text requested. Paywalled records keep metadata and abstract only.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timedelta, timezone
import hashlib
import json
from pathlib import Path
import re
import time
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode
from urllib.request import urlopen

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DOWNLOAD_ROOT = REPO_ROOT / "lectin_provenance" / "data" / "downloads" / "literature"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
DHAKA_TZ = timezone(timedelta(hours=6))
LOCAL_SUFFIXES = {".pdf", ".xml", ".docx", ".json"}


def http_get(url: str, retries: int = 3) -> bytes:
    """GET with a short delay and simple retry."""
    for attempt in range(retries):
        try:
            with urlopen(url, timeout=60) as response:
                content = response.read()
            time.sleep(0.25)
            return content
        except (HTTPError, URLError, TimeoutError):
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("unreachable")


def build_query(record: dict[str, Any]) -> str:
    if record.get("pmid"):
        return f"EXT_ID:{record['pmid']} AND SRC:MED"
    if record.get("pmcid"):
        return f"PMCID:{record['pmcid']}"
    if record.get("doi"):
        return f'DOI:"{record["doi"]}"'
    raise ValueError(f"Record {record.get('key')} needs pmid, pmcid or doi")


def search_core(record: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    url = f"{EPMC}/search?" + urlencode(
        {"query": build_query(record), "format": "json", "resultType": "core", "pageSize": 5}
    )
    hits = json.loads(http_get(url))["resultList"]["result"]
    if not hits:
        raise LookupError(f"No Europe PMC hit for {record}")
    return url, hits[0]


def affiliations(core: dict[str, Any]) -> list[str]:
    """Unique author affiliation strings from a core record."""
    found: list[str] = []
    for author in core.get("authorList", {}).get("author", []):
        for item in author.get("authorAffiliationDetailsList", {}).get("authorAffiliation", []):
            text = item.get("affiliation", "")
            if text and text not in found:
                found.append(text)
    if not found and core.get("affiliation"):
        found.append(core["affiliation"])
    return found


def summarize(core: dict[str, Any]) -> dict[str, Any]:
    """Reduce a core record to the fields used downstream."""
    affs = affiliations(core)
    authors = [a.get("fullName", "") for a in core.get("authorList", {}).get("author", [])]
    return {
        "pmid": core.get("pmid"),
        "pmcid": core.get("pmcid"),
        "doi": core.get("doi"),
        "title": re.sub(r"</?[a-z]+>", "", core.get("title", "")).replace("&lt;i&gt;", "").replace("&lt;/i&gt;", ""),
        "year": int(core["pubYear"]) if core.get("pubYear") else None,
        "journal": core.get("journalInfo", {}).get("journal", {}).get("title"),
        "authors": authors,
        "affiliations": affs,
        "bangladesh_affiliation": any("Bangladesh" in a for a in affs),
        "abstract": core.get("abstractText", ""),
        "is_open_access": core.get("isOpenAccess") == "Y",
        "in_pmc": core.get("inPMC") == "Y",
        "license": core.get("license"),
        "cited_by_count": core.get("citedByCount"),
        "has_references": core.get("hasReferences") == "Y",
    }


def fetch_edges(pmid: str, kind: str) -> list[str]:
    """Return PMIDs from the Europe PMC ``references`` or ``citations`` endpoint."""
    ids: list[str] = []
    page = 1
    while True:
        url = f"{EPMC}/MED/{pmid}/{kind}?" + urlencode({"format": "json", "pageSize": 1000, "page": page})
        data = json.loads(http_get(url))
        key = "referenceList" if kind == "references" else "citationList"
        items = data.get(key, {}).get("reference" if kind == "references" else "citation", [])
        ids.extend(str(i["id"]) for i in items if i.get("source") == "MED" and i.get("id"))
        if len(items) < 1000:
            return ids
        page += 1


def jats_license(xml_bytes: bytes) -> str | None:
    """Return the license statement printed in a JATS article, used when the API gives no license string."""
    match = re.search(rb"<ali:license_ref[^>]*>([^<]+)<", xml_bytes)
    if match:
        return match.group(1).decode("utf-8").strip()
    match = re.search(rb"<license-p>(.*?)</license-p>", xml_bytes, re.S)
    if match:
        return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", match.group(1).decode("utf-8"))).strip()[:300] or None
    return None


def sha256_bytes(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


def index_local_files(folder: Path) -> list[dict[str, Any]]:
    """Checksum every local PDF/XML/DOCX/JSON file below ``folder``."""
    rows = []
    for path in sorted(folder.rglob("*")):
        if path.is_file() and path.suffix.lower() in LOCAL_SUFFIXES:
            rows.append({
                "path": path.relative_to(REPO_ROOT).as_posix(),
                "bytes": path.stat().st_size,
                "sha256": sha256_bytes(path.read_bytes()),
            })
    return rows


def collect(config: dict[str, Any]) -> dict[str, Any]:
    folder = DOWNLOAD_ROOT / config["snapshot"]
    folder.mkdir(parents=True, exist_ok=True)
    manifest: dict[str, Any] = {
        "snapshot": config["snapshot"],
        "retrieved_at": datetime.now(timezone.utc).astimezone(DHAKA_TZ).isoformat(timespec="seconds"),
        "source": "Europe PMC REST API",
        "records": [],
    }
    for record in config["records"]:
        url, core = search_core(record)
        meta = summarize(core)
        entry: dict[str, Any] = {"key": record["key"], "query_url": url, **{k: meta[k] for k in (
            "pmid", "pmcid", "doi", "year", "is_open_access", "license", "bangladesh_affiliation")}}
        content = json.dumps(core, sort_keys=True, ensure_ascii=False).encode("utf-8")
        name = f"{record['key']}_metadata.json"
        (folder / name).write_bytes(content)
        entry["metadata_file"] = {"file": name, "sha256": sha256_bytes(content)}
        entry["full_text"] = {"status": "paywalled_or_unavailable"}
        if meta["is_open_access"] and meta["pmcid"]:
            xml_url = f"{EPMC}/{meta['pmcid']}/fullTextXML"
            try:
                body = http_get(xml_url)
                xml_name = f"{record['key']}_{meta['pmcid']}.xml"
                (folder / xml_name).write_bytes(body)
                license_text = meta["license"] or jats_license(body)
                entry["full_text"] = {
                    "status": "open_access_xml", "file": xml_name, "source": xml_url,
                    "sha256": sha256_bytes(body), "license": license_text,
                    "license_source": "europe_pmc_metadata" if meta["license"] else ("jats_xml" if license_text else "unverified"),
                }
            except (HTTPError, URLError):
                entry["full_text"] = {"status": "open_access_xml_download_failed", "source": xml_url}
        if meta["pmid"] and record.get("edges", True):
            refs = fetch_edges(meta["pmid"], "references")
            cites = fetch_edges(meta["pmid"], "citations")
            edge_body = json.dumps({"references": refs, "citations": cites}, sort_keys=True).encode()
            edge_name = f"{record['key']}_edges.json"
            (folder / edge_name).write_bytes(edge_body)
            entry["edges_file"] = {
                "file": edge_name, "sha256": sha256_bytes(edge_body),
                "references": len(refs), "citations": len(cites),
            }
        manifest["records"].append(entry)
    manifest["local_file_index"] = index_local_files(folder)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", help="YAML file with snapshot, manifest and records")
    args = parser.parse_args()
    config = yaml.safe_load(Path(args.sources).read_text(encoding="utf-8"))
    manifest = collect(config)
    target = REPO_ROOT / config["manifest"]
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    ok = sum(r["full_text"]["status"] == "open_access_xml" for r in manifest["records"])
    print(f"{len(manifest['records'])} records, {ok} open-access full texts -> {target}")


if __name__ == "__main__":
    main()
