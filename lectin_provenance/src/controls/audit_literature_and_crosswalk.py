"""Literature search provenance, endpoint adjudication sheet, and preparation-to-structure crosswalk.

Usage: python -m lectin_provenance.src.controls.audit_literature_and_crosswalk
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import yaml

from lectin_provenance.src.io_utils import LIT_DIR, REPO_ROOT, TABLES_DIR
from lectin_provenance.src.literature.build_dossiers import DOSSIERS_PATH
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV

LIT_PROV_CSV = TABLES_DIR / "literature_search_provenance.csv"
ADJUDICATION_SHEET_CSV = TABLES_DIR / "independent_group_endpoints.csv"
CROSSWALK_CSV = TABLES_DIR / "preparation_to_structure_crosswalk.csv"

GOLD_PATH = LIT_DIR / "extractor_reference_annotations.yaml"
REGISTRY_PAPERS_CSV = TABLES_DIR / "bd_lectin_papers.csv"
EVIDENCE_GRADES_CSV = TABLES_DIR / "anticancer_grades.csv"
MANIFEST_JSON = REPO_ROOT / "lectin_provenance" / "data" / "literature" / "literature_snapshot_manifest.json"

# Explicit preparation-to-structure metadata separating structural protein availability from local prep linkage
PREP_CROSSWALK_META: dict[str, dict[str, str]] = {
    "DLLII": {
        "bioassayed_prep_identity_status": "confirmed_direct_linkage",
        "source_organ_and_purification": "Lablab purpureus seeds; affinity-purified galactose lectin (DLL-II, alpha 30.7 kDa / beta 28.8 kDa)",
        "pdb_construct_notes": "3UJQ, 3UJO, 3UL2, 3UK9: native Lablab purpureus DLL-II homotetramer (chains A-D)",
        "rip_vs_crd_attribution": "Non-RIP legume L-type lectin; carbohydrate binding localized to canonical Ca2+/Mn2+ CRD (plus 3UJO adenine interface)",
    },
    "FRIL": {
        "bioassayed_prep_identity_status": "confirmed_direct_linkage",
        "source_organ_and_purification": "Lablab purpureus seeds; Flt3 receptor-interacting lectin (FRIL, 272 aa, mannose-affinity)",
        "pdb_construct_notes": "1QMO (homotetramer), 9VBW-9VC0 (FRIL complexed with Lewis X / N-glycan core)",
        "rip_vs_crd_attribution": "Non-RIP legume L-type lectin; carbohydrate specificity localized to canonical Ca2+/Mn2+ CRD",
    },
    "MCL": {
        "bioassayed_prep_identity_status": "species_mass_specificity_correspondence_unverified_local_prep",
        "source_organ_and_purification": "Bangladesh Momordica charantia seeds (PMID 25542240: galactose/lactose-inhibited fraction); no MS/Edman sequence in BD bioassay paper",
        "pdb_construct_notes": "4ZGR (Momordica charantia seed lectin Type-II RIP heterodimer: A catalytic N-glycosidase chain + B Ricin-B lectin chain)",
        "rip_vs_crd_attribution": "HIGH_RIP_CONFOUNDER: Type-II RIP; in vitro/in vivo cytotoxicity cannot be attributed solely to B-chain CRD without catalytically dead or sugar-blocked cancer-endpoint controls",
    },
    "TCSL": {
        "bioassayed_prep_identity_status": "species_mass_specificity_correspondence_unverified_local_prep",
        "source_organ_and_purification": "Bangladesh Trichosanthes cucumerina seeds (PMID 22185504: 56 kDa / 34+22 kDa subunits, Gal/Lac-inhibited); no MS/Edman sequence in BD bioassay paper",
        "pdb_construct_notes": "4HR6, 5Y42, 5Y97 (Trichosanthes anguina [taxonomic synonym] Type-II RIP Aalpha/Abeta + B chain)",
        "rip_vs_crd_attribution": "HIGH_RIP_CONFOUNDER: Type-II RIP; cytotoxicity may reflect A-chain rRNA N-glycosidase activity unless sugar-blocked on cancer endpoint",
    },
    "PEA": {
        "bioassayed_prep_identity_status": "species_mass_specificity_correspondence_unverified_local_prep",
        "source_organ_and_purification": "Bangladesh Pisum sativum seeds (PMID 23867650: Man/Glc-binding pea lectin); no peptide MS in BD bioassay paper",
        "pdb_construct_notes": "2BQP, 1BQP, 1OFS (Pisum sativum seed lectin alpha+beta dimer, UniProt P02867)",
        "rip_vs_crd_attribution": "Non-RIP legume L-type lectin; isoform parity vs commercial P02867 assumed by species/specificity",
    },
    "JACALIN": {
        "bioassayed_prep_identity_status": "confirmed_direct_linkage",
        "source_organ_and_purification": "Artocarpus integrifolia seeds; reference galactose/T-antigen lectin (alpha 133 aa + beta 20 aa)",
        "pdb_construct_notes": "1JAC, 1KU8, 1M26, 1PXD (tetrameric Jacalin-related beta-prism)",
        "rip_vs_crd_attribution": "Non-RIP reference comparator",
    },
    "PNA": {
        "bioassayed_prep_identity_status": "confirmed_direct_linkage",
        "source_organ_and_purification": "Arachis hypogaea seeds; reference T-antigen/Gal-binding lectin (273 aa)",
        "pdb_construct_notes": "2PEL, 1CR7, 1CIW (tetrameric legume L-type)",
        "rip_vs_crd_attribution": "Non-RIP reference comparator",
    },
    "SBA": {
        "bioassayed_prep_identity_status": "confirmed_direct_linkage",
        "source_organ_and_purification": "Glycine max seeds; reference GalNAc/Gal-binding agglutinin (285 aa)",
        "pdb_construct_notes": "2SBA, 1SBD, 1G9F (tetrameric legume L-type)",
        "rip_vs_crd_attribution": "Non-RIP reference comparator",
    },
    "LCA": {
        "bioassayed_prep_identity_status": "confirmed_direct_linkage",
        "source_organ_and_purification": "Lens culinaris seeds; reference Man/Glc-binding lectin (275 aa)",
        "pdb_construct_notes": "2LAL, 1LEM, 1LES (dimeric legume L-type)",
        "rip_vs_crd_attribution": "Non-RIP reference comparator",
    },
}


def main() -> None:
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    rec_by_key = {r["key"]: r for r in manifest.get("records", [])}
    retrieved_at = manifest.get("retrieved_at", "")

    with REGISTRY_PAPERS_CSV.open("r", encoding="utf-8") as h:
        papers = list(csv.DictReader(h))

    prov_rows: list[dict[str, Any]] = []
    for p in papers:
        mrec = rec_by_key.get(p["paper_key"], {})
        prov_rows.append({
            "pmid": p["pmid"],
            "paper_key": p["paper_key"],
            "candidate_id": p["candidate_id"],
            "registry_group": p["registry_group"],
            "inclusion_status": "excluded" if p["exclusion_reason"] else "included",
            "exclusion_reason": p["exclusion_reason"],
            "database_source": "Europe PMC / PubMed",
            "retrieved_at": retrieved_at,
            "query_url": mrec.get("query_url", ""),
            "pmcid": p["pmcid"],
            "full_text_access": p["full_text_status"],
            "text_scope_audited": "xml_full_text_available" if p["pmcid"] and p["full_text_status"] == "open_access_xml" else "abstract_only",
            "bangladesh_affiliation": p["bangladesh_affiliation"],
            "network_author_present": p["network_author_present"],
        })

    with LIT_PROV_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(prov_rows[0].keys()))
        w.writeheader()
        w.writerows(prov_rows)

    # Human verification sheet for the 25 gold-standard records + BD anticancer papers
    gold = yaml.safe_load(GOLD_PATH.read_text(encoding="utf-8"))
    paper_by_pmid = {p["pmid"]: p for p in papers}
    sheet_rows: list[dict[str, Any]] = []
    for g in gold["papers"]:
        pmid = str(g["pmid"])
        prec = paper_by_pmid.get(pmid, {})
        cells = [str(c).upper() for c in g.get("cell_lines", [])]
        sheet_rows.append({
            "pmid": pmid,
            "cohort": g.get("group", ""),
            "candidate_id": prec.get("candidate_id", ""),
            "text_scope": "abstract_only",
            "eac_in_vitro": "EAC" in cells and not bool(g.get("in_vivo")),
            "eac_in_vivo": "EAC" in cells and bool(g.get("in_vivo")),
            "human_cell_lines": ";".join(c for c in g.get("cell_lines", []) if str(c).upper() != "EAC"),
            "potency_ic50_lc50": ";".join(g.get("potency", [])),
            "normal_cell_control": "not_verified_in_abstract",
            "independent_cohort": not (prec.get("network_author_present") == "True"),
            "agglutination_inhibition_sugars": ";".join(g.get("inhibitory_sugars", [])),
            "sugar_blocking_of_cancer_endpoint": bool(g.get("sugar_blocking", False)),
            "curator_source": gold.get("annotator", "primary_curator"),
            "curation_status": gold.get("review_status", "reviewed"),
            "adjudication_notes": "",
        })

    with ADJUDICATION_SHEET_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(sheet_rows[0].keys()))
        w.writeheader()
        w.writerows(sheet_rows)

    # Preparation-to-structure crosswalk for all 22 dossiers
    with IDENTITY_CSV.open("r", encoding="utf-8") as h:
        ident_rows = list(csv.DictReader(h))
    with EVIDENCE_GRADES_CSV.open("r", encoding="utf-8") as h:
        grades = {r["candidate_id"]: r for r in csv.DictReader(h)}
    with DOSSIERS_PATH.open("r", encoding="utf-8") as h:
        dossiers = {r["candidate_id"]: r for r in csv.DictReader(h)}

    cw_rows: list[dict[str, Any]] = []
    for row in ident_rows:
        cid = row["candidate_id"]
        g = grades[cid]
        d = dossiers[cid]
        lvl = row["identity_level"]
        meta = PREP_CROSSWALK_META.get(cid, {})
        if cid in PREP_CROSSWALK_META:
            prep_status = meta["bioassayed_prep_identity_status"]
            organ_prep = meta["source_organ_and_purification"]
            pdb_notes = meta["pdb_construct_notes"]
            rip_notes = meta["rip_vs_crd_attribution"]
        elif lvl == "L3":
            prep_status = "unlinked_species_sequence_mismatch"
            organ_prep = f"BD preparation ({d.get('inhibitory_sugars', 'sugar unresolved')}); no MS/Edman sequence"
            pdb_notes = row["pdb_ids"] or "none_verified_for_prep"
            rip_notes = "Excluded from 3D modeling until peptide/sequence linkage is established"
        else:
            prep_status = "no_sequence_found_in_search_scope"
            organ_prep = f"BD preparation ({d.get('inhibitory_sugars', 'sugar unresolved')}); no soluble lectin sequence"
            pdb_notes = "none"
            rip_notes = "Excluded from 3D modeling; de novo LC-MS/MS sequencing target"

        grade = g["grade"]
        if grade == "D":
            grade_qual = "D_not_screened_in_anticancer_registry (reference/structural anchor)"
        elif g["single_network"] == "True":
            grade_qual = f"{grade}_single_network_bd_cohort (no_sugar_blocking_on_cancer_endpoint)"
        else:
            grade_qual = f"{grade}_multi_cohort"

        cw_rows.append({
            "candidate_id": cid,
            "species": row["species"],
            "lectin": row["lectin"],
            "role": row["role"],
            "identity_level": lvl,
            "structural_protein_available": bool(row["pdb_ids"].strip()),
            "pdb_ids": row["pdb_ids"],
            "uniprot_accession": row["uniprot_accession"],
            "bioassayed_prep_identity_status": prep_status,
            "source_organ_and_purification": organ_prep,
            "pdb_construct_notes": pdb_notes,
            "rip_vs_crd_attribution": rip_notes,
            "anticancer_grade": grade,
            "grade_coverage_qualification": grade_qual,
            "eligible_for_3d_modeling": row["eligible_for_3d_modeling"],
        })

    with CROSSWALK_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(cw_rows[0].keys()))
        w.writeheader()
        w.writerows(cw_rows)

    print(
        f"{len(prov_rows)} search provenance rows -> {LIT_PROV_CSV}; "
        f"{len(sheet_rows)} adjudication rows -> {ADJUDICATION_SHEET_CSV}; "
        f"{len(cw_rows)} crosswalk rows -> {CROSSWALK_CSV}"
    )


if __name__ == "__main__":
    main()
