"""Retrieve and cache UniProt, UniLectin3D, NCBI and InterPro sequence provenance for the candidates.

Usage: python -m lectin_provenance.src.sequences.fetch_sequences
"""

from __future__ import annotations

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

from lectin_provenance.src.io_utils import (
    STUDY_ROOT,
    REPO_ROOT,
    SEQ_DIR,
    SEQ_CACHE,
    TABLES_DIR,
    load_yaml,
    now_dhaka,
)
from workflows.common.manifest import sha256_file

MANIFEST_PATH = SEQ_DIR / "sequence_fetch_manifest.json"
PROVENANCE_CSV = TABLES_DIR / "candidate_sequence_provenance.csv"
CANDIDATE_FASTA = SEQ_DIR / "candidate_lectins.fasta"
USER_AGENT = "plant-lectin-provenance/1.0"


def _http_get_bytes(url: str, timeout: int = 25, retries: int = 3) -> bytes:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"HTTP GET failed for {url}: {last_err}")


def _http_post_bytes(url: str, payload: dict[str, Any], timeout: int = 35, retries: int = 3) -> bytes:
    data = json.dumps(payload).encode("utf-8")
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                data=data,
                headers={"Content-Type": "application/json", "User-Agent": USER_AGENT},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"HTTP POST failed for {url}: {last_err}")


def cached_json_get(cache_path: Path, url: str, allow_204: bool = False) -> tuple[Any, str]:
    """Fetch JSON via cache_path; return (parsed_obj, sha256)."""
    if not cache_path.is_file():
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        try:
            raw = _http_get_bytes(url)
            if not raw.strip() and allow_204:
                raw = b"{}"
        except Exception:
            if allow_204:
                raw = b"{}"
            else:
                raise
        cache_path.write_bytes(raw)
    digest = sha256_file(cache_path)
    text = cache_path.read_text(encoding="utf-8").strip()
    return (json.loads(text) if text else {}), digest


def cached_json_post(cache_path: Path, url: str, payload: dict[str, Any]) -> tuple[Any, str]:
    """Fetch POST JSON via cache_path; return (parsed_obj, sha256)."""
    if not cache_path.is_file():
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        raw = _http_post_bytes(url, payload)
        cache_path.write_bytes(raw)
    return json.loads(cache_path.read_text(encoding="utf-8")), sha256_file(cache_path)


def fetch_unilectin_plant_table(cache_dir: Path) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Retrieve all Plant lectins rows from UniLectin3D."""
    url = "https://unilectin.unige.ch/api/getlectins"
    payload = {
        "getcolumns": "lectin.lectin_id,lectin.pdb,chain,fold,class,family,origin,species,resolution,uniprot,protein_name",
        "wherecolumn": "origin",
        "isvalue": "Plant lectins",
        "limit": "-1",
    }
    cache_path = cache_dir / "unilectin3d_plant_lectins.json"
    raw_rows, digest = cached_json_post(cache_path, url, payload)
    header, body = raw_rows[0], raw_rows[1:]
    records = [dict(zip(header, row)) for row in body]
    meta = {
        "source": "UniLectin3D REST API",
        "url": url,
        "payload": payload,
        "cache_file": cache_path.relative_to(REPO_ROOT).as_posix(),
        "sha256": digest,
        "rows": len(records),
    }
    return records, meta


def _extract_uniprot_features(entry: dict[str, Any]) -> dict[str, Any]:
    seq_info = entry.get("sequence", {})
    pdbs = sorted({x["id"] for x in entry.get("uniProtKBCrossReferences", []) if x.get("database") == "PDB"})
    iprs = sorted({x["id"] for x in entry.get("uniProtKBCrossReferences", []) if x.get("database") == "InterPro"})
    desc = entry.get("proteinDescription", {})
    rec_name = (
        desc.get("recommendedName", {}).get("fullName", {}).get("value")
        or (desc.get("submissionNames") or [{}])[0].get("fullName", {}).get("value")
        or ""
    )
    feats = entry.get("features", [])
    signals = [f"{f['location']['start']['value']}-{f['location']['end']['value']}"
               for f in feats if f.get("type") == "Signal"]
    propeps = [f"{f['location']['start']['value']}-{f['location']['end']['value']}"
               for f in feats if f.get("type") == "Propeptide"]
    chains = [f"{f.get('description', 'Chain')}:{f['location']['start']['value']}-{f['location']['end']['value']}"
              for f in feats if f.get("type") == "Chain"]
    glyco = [int(f["location"]["start"]["value"]) for f in feats if f.get("type") == "Glycosylation"
             and f.get("location", {}).get("start", {}).get("value") is not None]
    disulf = [f"{f['location']['start']['value']}-{f['location']['end']['value']}"
              for f in feats if f.get("type") == "Disulfide bond"]
    return {
        "accession": entry.get("primaryAccession", ""),
        "entry_type": entry.get("entryType", ""),
        "organism": entry.get("organism", {}).get("scientificName", ""),
        "protein_name": rec_name,
        "length_aa": int(seq_info.get("length", 0)),
        "mol_weight_da": int(seq_info.get("molWeight", 0)),
        "sequence": seq_info.get("value", ""),
        "pdbs": pdbs,
        "interpro_ids": iprs,
        "signals": signals,
        "propeptides": propeps,
        "chains": chains,
        "glycosylation_sites": glyco,
        "disulfide_bonds": disulf,
    }


def _is_excluded_title(title: str, excluded_keywords: list[str]) -> bool:
    low = title.lower()
    return any(kw.lower() in low for kw in excluded_keywords)


def fetch_uniprot_entry(acc: str, cache_dir: Path) -> tuple[dict[str, Any], str]:
    url = f"https://rest.uniprot.org/uniprotkb/{urllib.parse.quote(acc)}.json"
    data, digest = cached_json_get(cache_dir / f"uniprot_{acc}.json", url)
    return _extract_uniprot_features(data), digest


def fetch_interpro_entries(acc: str, cache_dir: Path) -> tuple[list[dict[str, str]], str]:
    url = f"https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/{urllib.parse.quote(acc)}/"
    data, digest = cached_json_get(cache_dir / f"interpro_{acc}.json", url, allow_204=True)
    domains = []
    for rec in data.get("results", []):
        meta = rec.get("metadata", {})
        domains.append({
            "accession": meta.get("accession", ""),
            "name": meta.get("name", ""),
            "type": meta.get("type", ""),
        })
    return domains, digest


def fetch_ncbi_dq340864(cache_dir: Path) -> tuple[dict[str, Any], str]:
    cache_path = cache_dir / "ncbi_nuccore_DQ340864_cds.fasta"
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=DQ340864&rettype=fasta_cds_aa&retmode=text"
    if not cache_path.is_file():
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_bytes(_http_get_bytes(url))
    digest = sha256_file(cache_path)
    lines = [ln.strip() for ln in cache_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    header = lines[0][1:] if lines else ""
    seq = "".join(lines[1:]) if len(lines) > 1 else ""
    return {"accession": "ABC69036.1", "nuccore": "DQ340864", "header": header, "length_aa": len(seq), "sequence": seq}, digest


def main() -> None:
    SEQ_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    SEQ_CACHE.mkdir(parents=True, exist_ok=True)

    species_cfg = load_yaml(STUDY_ROOT / "configs" / "candidate_species.yaml")
    rules_cfg = load_yaml(STUDY_ROOT / "configs" / "identity_rules.yaml")
    synonyms_map: dict[str, list[str]] = rules_cfg.get("known_species_synonyms", {})
    excluded_kw: list[str] = rules_cfg.get("exclude_title_keywords", [])
    prep_links: dict[str, dict[str, Any]] = rules_cfg.get("preparation_links", {})

    ul_records, ul_meta = fetch_unilectin_plant_table(SEQ_CACHE)
    ncbi_dq, ncbi_dq_sha = fetch_ncbi_dq340864(SEQ_CACHE)

    api_snapshots: list[dict[str, Any]] = [
        ul_meta,
        {
            "source": "NCBI nuccore CDS (DQ340864)",
            "accession": ncbi_dq["accession"],
            "cache_file": (SEQ_CACHE / "ncbi_nuccore_DQ340864_cds.fasta").relative_to(REPO_ROOT).as_posix(),
            "sha256": ncbi_dq_sha,
        },
    ]
    fetched_uniprot_cache: dict[str, dict[str, Any]] = {}
    interpro_cache: dict[str, list[dict[str, str]]] = {}

    provenance_rows: list[dict[str, Any]] = []
    fasta_entries: list[tuple[str, str]] = []
    seen_fasta_ids: set[str] = set()

    for cand in species_cfg["candidates"]:
        cid = cand["id"]
        species = cand["species"]
        search_taxa = [species] + synonyms_map.get(cid, [])

        # UniProt search across species + synonyms
        org_clauses = " OR ".join(f'organism_name:"{sp}"' for sp in search_taxa)
        q_str = f"({org_clauses}) AND (lectin OR agglutinin OR jacalin)"
        up_url = (
            "https://rest.uniprot.org/uniprotkb/search?query="
            + urllib.parse.quote(q_str)
            + "&fields=accession,id,reviewed,protein_name,length,mass,xref_pdb,xref_interpro&size=25"
        )
        up_data, up_sha = cached_json_get(SEQ_CACHE / f"up_search_{cid}.json", up_url)
        api_snapshots.append({
            "candidate_id": cid,
            "source": "UniProt search",
            "cache_file": (SEQ_CACHE / f"up_search_{cid}.json").relative_to(REPO_ROOT).as_posix(),
            "sha256": up_sha,
        })

        soluble_accs: list[str] = []
        excluded_accs: list[str] = []
        for hit in up_data.get("results", []):
            acc = hit["primaryAccession"]
            pdesc = hit.get("proteinDescription", {})
            title = (
                pdesc.get("recommendedName", {}).get("fullName", {}).get("value")
                or (pdesc.get("submissionNames") or [{}])[0].get("fullName", {}).get("value")
                or ""
            )
            if _is_excluded_title(title, excluded_kw):
                excluded_accs.append(f"{acc}({title[:35]})")
            else:
                soluble_accs.append(acc)

        # UniLectin3D hits
        ul_matches = [
            r for r in ul_records
            if any(sp.lower() in (r.get("species") or "").lower() for sp in search_taxa)
        ]
        # Disambiguate Lablab purpureus DLL-II vs FRIL
        if cid == "DLLII":
            ul_matches = [r for r in ul_matches if r.get("uniprot") == "B3EWQ9"]
            soluble_accs = [a for a in soluble_accs if a == "B3EWQ9"] or ["B3EWQ9"]
        elif cid == "FRIL":
            ul_matches = [r for r in ul_matches if r.get("uniprot") == "Q9ZTA9"]
            soluble_accs = [a for a in soluble_accs if a == "Q9ZTA9"] or ["Q9ZTA9"]

        # Ensure primary accession from preparation_links (if UniProt) is included first
        primary_hint = prep_links.get(cid, {}).get("primary_accession", "")
        if primary_hint and not primary_hint.startswith(("ABC", "XP_", "NP_")):
            if primary_hint not in soluble_accs:
                soluble_accs.insert(0, primary_hint)
            else:
                soluble_accs = [primary_hint] + [a for a in soluble_accs if a != primary_hint]

        # NCBI soluble protein check for species lacking UniProt accessions
        ncbi_soluble: list[str] = []
        ncbi_excluded: list[str] = []
        if cid == "AML":
            ncbi_soluble = [ncbi_dq["accession"]]
        else:
            ncbi_q = "(" + " OR ".join(f'"{sp}"[Organism]' for sp in search_taxa) + ") AND (lectin OR agglutinin)"
            es_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=protein&term={urllib.parse.quote(ncbi_q)}&retmax=10&retmode=json"
            es_data, es_sha = cached_json_get(SEQ_CACHE / f"ncbi_esearch_{cid}.json", es_url)
            id_list = es_data.get("esearchresult", {}).get("idlist", [])
            if id_list:
                sum_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=protein&id={','.join(id_list)}&retmode=json"
                sum_data, _ = cached_json_get(SEQ_CACHE / f"ncbi_esum_{cid}.json", sum_url)
                res = sum_data.get("result", {})
                for uid in res.get("uids", []):
                    rec = res[uid]
                    acc_v = rec.get("accessionversion", uid)
                    ttl = rec.get("title", "")
                    if _is_excluded_title(ttl, excluded_kw):
                        ncbi_excluded.append(f"{acc_v}({ttl[:30]})")
                    elif "phloem" in ttl.lower() or "lectin" in ttl.lower() or "agglutinin" in ttl.lower():
                        if not any(acc_v.startswith(p) for p in ("4HR6", "5Y42", "5Y97", "4Z", "1QMO", "9VB", "3U", "1J", "1B", "1P", "1L")):
                            ncbi_soluble.append(acc_v)

        # Fetch full JSON + InterPro for verified NCBI RefSeq hint (if explicit) or top UniProt soluble hit
        primary_up_info: dict[str, Any] = {}
        ipr_domains: list[dict[str, str]] = []
        chosen_acc = ""
        seq_str = ""
        len_aa = 0
        mass_da = 0
        if primary_hint and primary_hint.startswith(("XP_", "NP_")):
            chosen_acc = primary_hint
            ncbi_fasta_path = SEQ_CACHE / f"ncbi_prot_{chosen_acc}.fasta"
            if not ncbi_fasta_path.is_file():
                f_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={urllib.parse.quote(chosen_acc)}&rettype=fasta&retmode=text"
                ncbi_fasta_path.write_bytes(_http_get_bytes(f_url))
            flines = [ln.strip() for ln in ncbi_fasta_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
            seq_str = "".join(flines[1:])
            len_aa = len(seq_str)
            api_snapshots.append({
                "candidate_id": cid,
                "source": f"NCBI protein FASTA {chosen_acc}",
                "cache_file": ncbi_fasta_path.relative_to(REPO_ROOT).as_posix(),
                "sha256": sha256_file(ncbi_fasta_path),
            })
        elif soluble_accs:
            chosen_acc = soluble_accs[0]
            if chosen_acc not in fetched_uniprot_cache:
                info, sha_u = fetch_uniprot_entry(chosen_acc, SEQ_CACHE)
                fetched_uniprot_cache[chosen_acc] = info
                api_snapshots.append({
                    "candidate_id": cid,
                    "source": f"UniProt entry {chosen_acc}",
                    "cache_file": (SEQ_CACHE / f"uniprot_{chosen_acc}.json").relative_to(REPO_ROOT).as_posix(),
                    "sha256": sha_u,
                })
            primary_up_info = fetched_uniprot_cache[chosen_acc]
            if chosen_acc not in interpro_cache:
                ipr_list, sha_i = fetch_interpro_entries(chosen_acc, SEQ_CACHE)
                interpro_cache[chosen_acc] = ipr_list
                api_snapshots.append({
                    "candidate_id": cid,
                    "source": f"InterPro entry {chosen_acc}",
                    "cache_file": (SEQ_CACHE / f"interpro_{chosen_acc}.json").relative_to(REPO_ROOT).as_posix(),
                    "sha256": sha_i,
                })
            ipr_domains = interpro_cache[chosen_acc]
            seq_str = primary_up_info["sequence"]
            len_aa = primary_up_info["length_aa"]
            mass_da = primary_up_info["mol_weight_da"]
        elif cid == "AML":
            chosen_acc = ncbi_dq["accession"]
            seq_str = ncbi_dq["sequence"]
            len_aa = ncbi_dq["length_aa"]

        pdbs = sorted({r["pdb"] for r in ul_matches if r.get("pdb")} | set(primary_up_info.get("pdbs", [])))
        ul_classes = sorted({r.get("class") or "" for r in ul_matches if r.get("class")})
        ipr_strs = [f"{d['accession']}:{d['name']}" for d in ipr_domains if d.get("accession")] or primary_up_info.get("interpro_ids", [])

        if seq_str and chosen_acc and f"{cid}|{chosen_acc}" not in seen_fasta_ids:
            seen_fasta_ids.add(f"{cid}|{chosen_acc}")
            fasta_entries.append((f"{cid}|{chosen_acc}|{species.replace(' ', '_')}", seq_str))

        provenance_rows.append({
            "candidate_id": cid,
            "species": species,
            "lectin": cand["lectin"],
            "role": cand["role"],
            "search_taxa": ";".join(search_taxa),
            "uniprot_soluble_accessions": ";".join(soluble_accs),
            "ncbi_soluble_accessions": ";".join(ncbi_soluble),
            "unilectin3d_pdbs": ";".join(sorted({r["pdb"] for r in ul_matches if r.get("pdb")})),
            "uniprot_pdbs": ";".join(primary_up_info.get("pdbs", [])),
            "all_pdbs": ";".join(pdbs),
            "unilectin3d_classes": ";".join(ul_classes),
            "primary_accession": chosen_acc,
            "entry_type": primary_up_info.get("entry_type", "NCBI" if chosen_acc and not soluble_accs else ""),
            "length_aa": len_aa,
            "mol_weight_da": mass_da,
            "interpro_domains": ";".join(ipr_strs),
            "signal_range": ";".join(primary_up_info.get("signals", [])),
            "propeptide_range": ";".join(primary_up_info.get("propeptides", [])),
            "chains": ";".join(primary_up_info.get("chains", [])),
            "glycosylation_positions": ";".join(str(x) for x in primary_up_info.get("glycosylation_sites", [])),
            "disulfide_bonds": ";".join(primary_up_info.get("disulfide_bonds", [])),
            "excluded_nonlectin_or_kinase_hits": ";".join(excluded_accs[:4] + ncbi_excluded[:4]),
        })

    # Write candidate FASTA
    with CANDIDATE_FASTA.open("w", encoding="utf-8") as handle:
        for hdr, seq in fasta_entries:
            handle.write(f">{hdr}\n")
            for i in range(0, len(seq), 70):
                handle.write(seq[i : i + 70] + "\n")

    # Write provenance CSV
    fieldnames = list(provenance_rows[0].keys())
    with PROVENANCE_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(provenance_rows)

    manifest = {
        "task": "sequence_provenance",
        "fetched_at": now_dhaka().isoformat(timespec="seconds"),
        "candidates": len(provenance_rows),
        "candidates_with_sequence": sum(1 for r in provenance_rows if r["length_aa"] > 0),
        "candidates_with_pdb": sum(1 for r in provenance_rows if r["all_pdbs"]),
        "outputs": {
            "provenance_csv": PROVENANCE_CSV.relative_to(REPO_ROOT).as_posix(),
            "provenance_sha256": sha256_file(PROVENANCE_CSV),
            "candidate_fasta": CANDIDATE_FASTA.relative_to(REPO_ROOT).as_posix(),
            "candidate_fasta_sha256": sha256_file(CANDIDATE_FASTA),
        },
        "api_snapshots": api_snapshots,
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"{manifest['candidates']} candidates, {manifest['candidates_with_sequence']} with sequences, {manifest['candidates_with_pdb']} with PDBs -> {PROVENANCE_CSV}")


if __name__ == "__main__":
    main()
