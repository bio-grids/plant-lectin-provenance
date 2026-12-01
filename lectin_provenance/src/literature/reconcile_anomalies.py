"""Reconcile known Bangladeshi lectin literature anomalies using quote-anchored evidence.

Usage: python -m lectin_provenance.src.literature.reconcile_anomalies
Every fact in the output cites a PMID and a verbatim quote from the evidence table, or a number from the
network audit and the frozen protein registry.
"""

from __future__ import annotations

import json

import pandas as pd

from lectin_provenance.src.io_utils import REPO_ROOT, TABLES_DIR, load_yaml
from lectin_provenance.src.literature.extract_evidence import EVIDENCE_PATH
from lectin_provenance.src.literature.network_audit import OUTPUT_PATH as NETWORK_PATH

OUTPUT = TABLES_DIR / "literature_anomaly_reconciliation.csv"


def fact(evidence: pd.DataFrame, pmid: str, field: str, value=None) -> dict:
    rows = evidence[(evidence["pmid"] == pmid) & (evidence["field"] == field) & (evidence["source_text"] == "abstract")]
    if value is not None:
        rows = rows[rows["value"].astype(str).str.lower() == str(value).lower()]
    if rows.empty:
        raise LookupError(f"No evidence for PMID {pmid} {field}={value}")
    row = rows.iloc[0]
    return {"pmid": pmid, "field": field, "value": row["value"], "quote": row["quote"]}


def render(facts: list[dict]) -> str:
    return " || ".join(f"PMID {f['pmid']} {f['field']}={f['value']}: \"{f['quote']}\"" for f in facts)


def build() -> pd.DataFrame:
    evidence = pd.read_csv(EVIDENCE_PATH, dtype={"pmid": str})
    network = json.loads(NETWORK_PATH.read_text(encoding="utf-8"))
    dll = load_yaml(REPO_ROOT / "lectin_provenance/data/literature/dll2_isoform_reconciliation.yaml")["uniprot_entry"]
    rows = []

    krl_2011 = fact(evidence, "21707523", "mw_kda", 29.0)
    krl_2019 = fact(evidence, "31505204", "mw_kda", 29.0)
    krl2_2017 = fact(evidence, "28461165", "mw_kda", 21.0)
    krl_sugar = fact(evidence, "21707523", "inhibitory_sugar")
    krl2_sugar = fact(evidence, "28461165", "inhibitory_sugar")
    rows.append({
        "anomaly_id": "A1_KRL_vs_KRL2",
        "entities": "KRL; KRL-2 (Kaempferia rotunda)",
        "facts": render([krl_2011, krl_sugar, krl2_2017, krl2_sugar, krl_2019]),
        "determination": "Two different preparations. KRL (29 kDa) is inhibited by mannose/glucose derivatives; KRL-2 (21 kDa) by a galactoside. "
                         "The 2019 colon-cancer paper reports 29 kDa and therefore refers to KRL, not KRL-2. No sequence is linked to either.",
        "identity_consequence": "Keep separate dossiers. Both L4 until a deposited sequence or peptide mass-spectrometry match exists.",
        "recommended_action": "The preparations have separate evidence records and neither has a verified peptide sequence.",
    })

    cdna_mass = fact(evidence, "17167199", "mw_kda", 29.7)
    aml_mass = fact(evidence, "38614377", "mw_kda", 11.0)
    aml_sugar = fact(evidence, "38614377", "inhibitory_sugar")
    ratio = round(float(cdna_mass["value"]) / float(aml_mass["value"]), 2)
    rows.append({
        "anomaly_id": "A2_AML_DQ340864_vs_11kDa",
        "entities": "AML (Alocasia macrorrhiza); GenBank DQ340864",
        "facts": render([cdna_mass, aml_mass, aml_sugar]) + f" || mass ratio cDNA product / purified subunit = {ratio}",
        "determination": "The cloned cDNA (DQ340864) is a mannose-binding lectin precursor of 29.7 kDa from a different laboratory. "
                         "The purified 11.0 kDa protein is also mannose-sensitive, but no peptide sequence or mass-spectrometry match links it to DQ340864. "
                         "Proteolytic processing of an Araceae precursor is plausible but unproven.",
        "identity_consequence": "L3: sequence exists for the species but is not linked to the characterized protein.",
        "recommended_action": "The AML preparation has no peptide-level match to the DQ340864 translation.",
    })

    tdsl_mass = fact(evidence, "33817805", "mw_kda", 57.0)
    rows.append({
        "anomaly_id": "A3_TDSL_isoforms",
        "entities": "TDSL (Trichosanthes dioica)",
        "facts": render([tdsl_mass]),
        "determination": "Only one report characterizes TDSL (57 kDa, galactose-affinity). The registry contains no sequence, subunit or isoform data, "
                         "so seed isoforms cannot be reconciled.",
        "identity_consequence": "L4: purification mass and hemagglutination only.",
        "recommended_action": "Preparation sequence unavailable.",
    })

    rows.append({
        "anomaly_id": "A4_DLL_DLLII_FRIL",
        "entities": "DLL; DLL-II; FRIL (Lablab purpureus)",
        "facts": f"Frozen protein registry: DLL-II is UniProt {dll['accession']} ({dll['entry_id']}), alpha {dll['alpha_length_aa']} aa and beta {dll['beta_length_aa']} aa "
                 f"(PMID 18787949). FRIL is the separate comparator entry Q9ZTA9 (272 aa; PDB 1QMO, 9VBW).",
        "determination": "DLL-II and FRIL are different proteins from the same species. The registry holds no separate DLL entity beyond DLL-II, "
                         "so older 'DLL' reports remain ambiguous between the two until their purification details are checked.",
        "identity_consequence": "DLL-II: L1 (verified sequence and crystal structures). FRIL: L1 as a separate comparator.",
        "recommended_action": "Older DLL reports remain ambiguous without a match in purification and mass data.",
    })

    rows.append({
        "anomaly_id": "A5_self_citation_and_network_concentration",
        "entities": f"Bangladeshi EAC lectin literature (author {network['network_author']})",
        "facts": f"{network['bd_eac_lectin_papers_with_network_author']} of {network['bd_eac_lectin_papers']} Europe PMC Bangladeshi Ehrlich-carcinoma lectin papers "
                 f"include the network author. Across {network['registry_papers_with_network_author']} registry papers, {network['aggregate_self_citation_share']:.1%} of references point to the network's own lectin papers "
                 f"(query provenance in eac_network_bias.json).",
        "determination": "The anticancer evidence for these lectins comes from one author network, with no independent replication in the registry.",
        "identity_consequence": "None. It limits anticancer grades: single-network papers cannot support independent confirmation.",
        "recommended_action": "The corpus contains no independent replication of these anticancer findings.",
    })
    return pd.DataFrame(rows)


def main() -> None:
    frame = build()
    frame.to_csv(OUTPUT, index=False)
    print(f"{len(frame)} anomalies -> {OUTPUT.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
