"""Build a non-redundant UniLectin3D + reviewed UniProt Plant Lectin reference atlas.

Usage: python -m lectin_provenance.src.sequences.build_reference_atlas
"""

from __future__ import annotations

import csv
import json
import urllib.parse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from lectin_provenance.src.io_utils import (
    STUDY_ROOT,
    REPO_ROOT,
    SEQ_DIR,
    SEQ_CACHE,
    TABLES_DIR,
    load_yaml,
)
from lectin_provenance.src.sequences.fetch_sequences import (
    _extract_uniprot_features,
    _is_excluded_title,
    cached_json_get,
    fetch_unilectin_plant_table,
)
from workflows.common.manifest import sha256_file

ATLAS_FASTA = SEQ_DIR / "unilectin3d_plant_atlas.fasta"
ATLAS_CSV = TABLES_DIR / "unilectin3d_plant_atlas.csv"

FIVE_TARGET_FOLDS = (
    "Legume L-type",
    "Jacalin-related",
    "Monocot GNA-like",
    "Hevein/Chitin-binding",
    "Ricin-B",
)

UNILEC_CLASS_MAP = {
    "L-type (legume lectin)": "Legume L-type",
    "Jacalin-like": "Jacalin-related",
    "Monocot-lectin like": "Monocot GNA-like",
    "hevein-like": "Hevein/Chitin-binding",
    "Ricin-like": "Ricin-B",
    "Nictaba and Phloem lectin-like": "Nictaba/Phloem PP2",
    "LysM-like": "LysM-like",
    "Chi-lectin": "Chitinase-like",
    "Amaranthin-like": "Amaranthin-like",
    "Ginkbilobin": "Ginkbilobin-like",
    "cyanovirin-like": "Cyanovirin-like",
}


def _map_fold_from_ipr(interpro_ids: list[str], domain_top_iprs: dict[str, set[str]]) -> str:
    ipr_set = set(interpro_ids)
    for fold in FIVE_TARGET_FOLDS:
        if ipr_set & domain_top_iprs[fold]:
            return fold
    return "Other plant lectin"


def _is_valid_uniprot_acc(acc: str) -> bool:
    import re
    return bool(re.fullmatch(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})", acc))


def _batch_fetch_uniprot(accessions: list[str], cache_dir: Path, prefix: str = "up_batch") -> dict[str, dict[str, Any]]:
    results: dict[str, dict[str, Any]] = {}
    clean = sorted({a.strip() for a in accessions if a and _is_valid_uniprot_acc(a.strip())})
    for idx in range(0, len(clean), 80):
        chunk = clean[idx : idx + 80]
        url = f"https://rest.uniprot.org/uniprotkb/accessions?accessions={','.join(chunk)}&format=json"
        data, _ = cached_json_get(cache_dir / f"{prefix}_{idx // 80}.json", url)
        for entry in data.get("results", []):
            feat = _extract_uniprot_features(entry)
            if feat["accession"]:
                results[feat["accession"]] = feat
    return results


def _search_uniprot_plant_lectins(query: str, cache_name: str, cache_dir: Path, max_records: int = 250) -> list[dict[str, Any]]:
    url = (
        "https://rest.uniprot.org/uniprotkb/search?query="
        + urllib.parse.quote(query)
        + f"&fields=accession,id,reviewed,organism_name,protein_name,length,mass,xref_pdb,xref_interpro,sequence&size={min(max_records, 500)}"
    )
    data, _ = cached_json_get(cache_dir / f"{cache_name}.json", url)
    out = []
    for entry in data.get("results", []):
        out.append(_extract_uniprot_features(entry))
    return out


def main() -> None:
    rules_cfg = load_yaml(STUDY_ROOT / "configs" / "identity_rules.yaml")
    excluded_kw: list[str] = rules_cfg.get("exclude_title_keywords", [])

    # 1. Start from all UniLectin3D Plant lectins (all 493 PDB rows -> ~126 unique UniProt entries)
    ul_records, _ = fetch_unilectin_plant_table(SEQ_CACHE)
    by_up: dict[str, dict[str, Any]] = {}
    for row in ul_records:
        acc = (row.get("uniprot") or "").strip()
        if not acc:
            continue
        fold_std = UNILEC_CLASS_MAP.get(row.get("class") or "", "Other plant lectin")
        rec = by_up.setdefault(acc, {
            "uniprot_accession": acc,
            "species": row.get("species", ""),
            "fold_family": fold_std,
            "source_db": "UniLectin3D",
            "pdbs": set(),
            "protein_name": row.get("protein_name", ""),
        })
        if row.get("pdb"):
            rec["pdbs"].add(row["pdb"])

    ul_up_info = _batch_fetch_uniprot(list(by_up), SEQ_CACHE, prefix="atlas_ul_batch")

    # Learn verified characteristic InterPro superfamily/domain IDs directly from UniLectin3D folds
    fold_ipr_counts: dict[str, Counter[str]] = defaultdict(Counter)
    for acc, rec in by_up.items():
        up = ul_up_info.get(acc, {})
        fold = rec["fold_family"]
        if fold in FIVE_TARGET_FOLDS:
            for ipr in up.get("interpro_ids", []):
                fold_ipr_counts[fold][ipr] += 1

    # Keep InterPro IDs strongly enriched (>= 30% of UniLectin entries in that fold and specific to 1 fold)
    fold_specific_iprs: dict[str, set[str]] = defaultdict(set)
    ipr_fold_owners: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for fold, cnt in fold_ipr_counts.items():
        n_fold = sum(1 for r in by_up.values() if r["fold_family"] == fold)
        for ipr, c in cnt.items():
            if c >= max(2, int(0.25 * n_fold)):
                ipr_fold_owners[ipr].append((fold, c))
    for ipr, owners in ipr_fold_owners.items():
        if len(owners) == 1:
            fold_specific_iprs[owners[0][0]].add(ipr)

    # 2. Supplement with reviewed (and representative per fold) Viridiplantae lectins from UniProt
    supplemental: list[tuple[str, list[dict[str, Any]]]] = []
    kw_hits = _search_uniprot_plant_lectins(
        "(taxonomy_id:33090) AND (reviewed:true) AND ((keyword:KW-0430) OR lectin OR agglutinin)",
        "atlas_uniprot_plant_reviewed",
        SEQ_CACHE,
        max_records=500,
    )
    supplemental.append(("UniProtKB_reviewed", kw_hits))

    for fold in FIVE_TARGET_FOLDS:
        iprs = sorted(fold_specific_iprs.get(fold, set()))[:3]
        if iprs:
            ipr_q = " OR ".join(f"xref:interpro-{ipr}" for ipr in iprs)
            q = f"(taxonomy_id:33090) AND ({ipr_q}) AND (length:[60 TO 800])"
            tag = fold.lower().replace("/", "_").replace(" ", "_").replace("-", "_")
            hits = _search_uniprot_plant_lectins(q, f"atlas_fold_{tag}", SEQ_CACHE, max_records=220)
            supplemental.append((f"UniProt_InterPro_{tag}", hits))

    atlas_rows: dict[str, dict[str, Any]] = {}
    seen_seqs: dict[str, str] = {}

    def _register_entry(acc: str, seq: str, species: str, name: str, fold: str, source_db: str, pdbs: list[str], iprs: list[str]) -> None:
        if not seq or len(seq) < 50 or len(seq) > 1200:
            return
        if _is_excluded_title(name, excluded_kw):
            return
        # Deduplicate exact amino-acid sequences (prefer UniLectin3D / lower accession)
        if seq in seen_seqs:
            return
        seen_seqs[seq] = acc
        atlas_rows[acc] = {
            "uniprot_accession": acc,
            "species": species,
            "protein_name": name,
            "fold_family": fold,
            "source_db": source_db,
            "length_aa": len(seq),
            "pdb_ids": ";".join(sorted(set(pdbs))),
            "interpro_ids": ";".join(sorted(set(iprs))),
            "sequence": seq,
        }

    # First prioritize all UniLectin3D Plant lectins
    for acc in sorted(by_up):
        rec = by_up[acc]
        up = ul_up_info.get(acc)
        if not up or not up.get("sequence"):
            continue
        _register_entry(
            acc,
            up["sequence"],
            rec["species"] or up["organism"],
            rec["protein_name"] or up["protein_name"],
            rec["fold_family"],
            "UniLectin3D",
            sorted(rec["pdbs"] | set(up["pdbs"])),
            up["interpro_ids"],
        )

    # Next register supplemental reviewed/InterPro Viridiplantae lectins
    fold_target_cap = 160
    for src_label, batch in supplemental:
        for up in batch:
            acc = up["accession"]
            if acc in atlas_rows:
                continue
            fold = _map_fold_from_ipr(up.get("interpro_ids", []), fold_specific_iprs)
            if fold == "Other plant lectin":
                nm = up.get("protein_name", "").lower()
                if "jacalin" in nm:
                    fold = "Jacalin-related"
                elif "ricin" in nm or "agglutinin" in nm and "galactose" in nm and "abrus" in up.get("organism", "").lower():
                    fold = "Ricin-B"
                elif "mannose" in nm and ("bulb" in nm or "curculin" in nm or "galanthus" in nm or "narcissus" in nm):
                    fold = "Monocot GNA-like"
                elif "hevein" in nm or "chitin-binding lectin" in nm or "wheat germ" in nm:
                    fold = "Hevein/Chitin-binding"
                elif "legume" in nm or "concanavalin" in nm or "lectin" in nm and any(g in up.get("organism", "") for g in ("Phaseolus", "Vicia", "Lathyrus", "Canavalia", "Erythrina", "Dolichos", "Lablab", "Pisum", "Lens", "Glycine", "Arachis")):
                    fold = "Legume L-type"
            curr_count = sum(1 for r in atlas_rows.values() if r["fold_family"] == fold)
            if curr_count >= fold_target_cap:
                continue
            _register_entry(
                acc,
                up["sequence"],
                up["organism"],
                up["protein_name"],
                fold,
                src_label,
                up.get("pdbs", []),
                up.get("interpro_ids", []),
            )

    sorted_rows = sorted(atlas_rows.values(), key=lambda r: (r["fold_family"], r["uniprot_accession"]))
    with ATLAS_FASTA.open("w", encoding="utf-8") as handle:
        for r in sorted_rows:
            fold_tok = r["fold_family"].replace(" ", "_").replace("/", "_")
            sp_tok = (r["species"] or "Unknown").replace(" ", "_")
            handle.write(f">{r['uniprot_accession']}|{fold_tok}|{sp_tok}\n")
            seq = r["sequence"]
            for i in range(0, len(seq), 70):
                handle.write(seq[i : i + 70] + "\n")

    cols = ["uniprot_accession", "species", "protein_name", "fold_family", "source_db", "length_aa", "pdb_ids", "interpro_ids"]
    with ATLAS_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols)
        writer.writeheader()
        for r in sorted_rows:
            writer.writerow({k: r[k] for k in cols})

    fold_counts = Counter(r["fold_family"] for r in sorted_rows)
    print(f"{len(sorted_rows)} deduplicated plant lectins -> {ATLAS_CSV}; folds={dict(sorted(fold_counts.items()))}")


if __name__ == "__main__":
    main()
