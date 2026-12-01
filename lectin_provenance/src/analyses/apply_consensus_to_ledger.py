"""Write the consensus states (adjudication_consensus.csv) into the endpoint ledger's user_state_* columns and mark which papers were read from the text.
States: R -> reported, NF -> not_found_after_complete_review, NA -> not_assessed. Brine-shrimp LC50 is not a ledger endpoint (it is kept in the consensus file and Table 2).
Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.apply_consensus_to_ledger  (then endpoint_ledger_recompute)
"""
import pandas as pd

from workflows.lectin_common import ROOT

STUDY = ROOT / "lectin_provenance"; L = pd.read_csv(STUDY / "evidence_ledger/endpoint_ledger.csv", dtype=str).fillna(""); C = pd.read_csv(STUDY / "adjudication/adjudication_consensus.csv", dtype=str, keep_default_na=False).set_index("pmid")
MAP = {"R": "reported", "NF": "not_found_after_complete_review", "NA": "not_assessed"}; EP = {"eac_in_vitro": "eac_in_vitro", "human_cell_lines": "human_cell_lines", "eac_in_vivo": "eac_in_vivo", "potency": "potency_tumour", "normal_cell_control": "normal_cell_control",
      "normal_animal_comparison": "normal_animal_comparison", "inhibiting_sugars": "inhibiting_sugars", "sugar_blocks_cancer_endpoint": "sugar_blocks_cancer_endpoint"}
for i, r in L.iterrows():
    if r.pmid in C.index:
        for led, con in EP.items():
            L.loc[i, f"user_state_{led}"] = MAP[C.loc[r.pmid, con]]
        b = C.loc[r.pmid, "text_basis"]; L.loc[i, "user_full_text_read"] = "yes" if b in ("PDF", "XML") else "no"
        L.loc[i, "user_note"] = f"first curator check against the paper ({b}); {C.loc[r.pmid, 'evidence_note']}"[:400]
L.to_csv(STUDY / "evidence_ledger/endpoint_ledger.csv", index=False); print(int((L.user_full_text_read == "yes").sum()), "papers read;", int((L.user_full_text_read == "no").sum()), "not read in full")
