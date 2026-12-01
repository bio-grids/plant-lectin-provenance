"""Deterministic L1-L4 molecular identity classification for all 22 candidates.

Usage: python -m lectin_provenance.src.sequences.assign_identity
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from lectin_provenance.src.io_utils import STUDY_ROOT, TABLES_DIR, load_yaml
from lectin_provenance.src.sequences.fetch_sequences import PROVENANCE_CSV

IDENTITY_CSV = TABLES_DIR / "identity_levels.csv"

FOLD_BY_IPR_OR_CLASS = [
    ("L-type (legume lectin)", "Legume L-type"),
    ("Concanavalin A-like", "Legume L-type"),
    ("Legume lectin", "Legume L-type"),
    ("Jacalin-like", "Jacalin-related"),
    ("Jacalin-related", "Jacalin-related"),
    ("Ricin-like", "Ricin-B"),
    ("Ricin B", "Ricin-B"),
    ("hevein-like", "Hevein/Chitin-binding"),
    ("Chitin-binding", "Hevein/Chitin-binding"),
    ("Monocot-lectin", "Monocot GNA-like"),
    ("Bulb-type mannose", "Monocot GNA-like"),
    ("Phloem protein 2", "Nictaba/Phloem PP2"),
    ("Nictaba", "Nictaba/Phloem PP2"),
    ("Antimicrobial", "Hevein/Chitin-binding (non-matching peptide)"),
]


def infer_fold_class(row: dict[str, str]) -> str:
    combined = " | ".join([row.get("unilectin3d_classes", ""), row.get("interpro_domains", "")])
    for needle, label in FOLD_BY_IPR_OR_CLASS:
        if needle.lower() in combined.lower():
            return label
    if row["candidate_id"] == "AML":
        return "Monocot GNA-like (precursor cDNA only)"
    if row["candidate_id"] == "CPL":
        return "Nictaba/Phloem PP2 (unlinked species ref)"
    return "Unassigned (no verified soluble lectin sequence)"


def classify_candidate(row: dict[str, str], rules_cfg: dict[str, Any]) -> tuple[str, bool, str, str]:
    cid = row["candidate_id"]
    prep_links = rules_cfg.get("preparation_links", {})
    link_info = prep_links.get(cid, {})
    link_confirmed = bool(link_info.get("preparation_link_confirmed", False))
    has_seq = int(row.get("length_aa") or 0) > 0 and bool(row.get("primary_accession"))
    has_pdb = bool((row.get("all_pdbs") or "").strip())

    if has_seq and link_confirmed and has_pdb:
        level = "L1"
        rationale = (
            f"L1 (sequence + PDB verified): {link_info.get('link_evidence', '')} "
            f"Structures: {row['all_pdbs']}."
        )
    elif has_seq and link_confirmed:
        level = "L2"
        rationale = f"L2 (verified sequence linked, no PDB): {link_info.get('link_evidence', '')}"
    elif has_seq:
        level = "L3"
        default_ev = f"Accession {row['primary_accession']} unlinked to characterized prep."
        rationale = f"L3 (species-level sequence without verified prep link): {link_info.get('link_evidence', default_ev)}"
    else:
        level = "L4"
        excl = row.get("excluded_nonlectin_or_kinase_hits", "")
        excl_note = f" Filtered non-lectin/kinase/plastid hits: {excl}." if excl else ""
        rationale = (
            f"L4 (no verified soluble lectin sequence in UniProt, UniLectin3D or NCBI Protein).{excl_note}"
        )
    eligible = level in {"L1", "L2"}
    return level, eligible, link_info.get("link_evidence", "No soluble lectin accession linked."), rationale


def main() -> None:
    rules_cfg = load_yaml(STUDY_ROOT / "configs" / "identity_rules.yaml")
    with PROVENANCE_CSV.open("r", encoding="utf-8") as handle:
        prov_rows = list(csv.DictReader(handle))

    out_rows: list[dict[str, Any]] = []
    for row in prov_rows:
        level, eligible, link_evidence, rationale = classify_candidate(row, rules_cfg)
        out_rows.append({
            "candidate_id": row["candidate_id"],
            "species": row["species"],
            "lectin": row["lectin"],
            "role": row["role"],
            "identity_level": level,
            "eligible_for_3d_modeling": eligible,
            "uniprot_accession": row["primary_accession"] if not row["primary_accession"].startswith(("ABC", "XP_", "NP_")) else "",
            "ncbi_accession": row["primary_accession"] if row["primary_accession"].startswith(("ABC", "XP_", "NP_")) else row["ncbi_soluble_accessions"],
            "pdb_ids": row["all_pdbs"],
            "interpro_domains": row["interpro_domains"],
            "fold_class": infer_fold_class(row),
            "link_evidence": link_evidence,
            "rationale": rationale,
        })

    fieldnames = list(out_rows[0].keys())
    with IDENTITY_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(out_rows)

    counts = {}
    for r in out_rows:
        counts[r["identity_level"]] = counts.get(r["identity_level"], 0) + 1
    print(f"{len(out_rows)} candidates classified {dict(sorted(counts.items()))} -> {IDENTITY_CSV}")


if __name__ == "__main__":
    main()
