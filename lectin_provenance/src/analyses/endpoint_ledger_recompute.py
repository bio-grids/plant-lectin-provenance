"""Apply the reader's states from evidence_ledger/endpoint_ledger.csv (user_state_* columns) and recompute endpoint counts with four states and explicit denominators.

Effective state = user_state_<endpoint> when filled, otherwise the proposed state. Outputs (evidence_ledger/):
  endpoint_states_summary.csv   per cohort and endpoint: reported / explicitly not performed / not found after complete review / not assessed, and the share reported among assessed papers
  endpoint_changes_for_grading.csv   papers where a user state changes whether an endpoint is reported (re-check their evidence grade and the dossier)
Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.endpoint_ledger_recompute
"""
import pandas as pd

from workflows.lectin_common import ROOT

OUT = ROOT / "lectin_provenance/evidence_ledger"; L = pd.read_csv(OUT / "endpoint_ledger.csv", dtype=str).fillna("")
EP = [c[len("user_state_"):] for c in L.columns if c.startswith("user_state_")]; VALID = {"reported", "explicitly_not_performed", "not_found_after_complete_review", "not_assessed"}
bad = [(r.pmid, e, r[f"user_state_{e}"]) for _, r in L.iterrows() for e in EP if r[f"user_state_{e}"] and r[f"user_state_{e}"] not in VALID]
assert not bad, f"invalid user states: {bad}"
rows, chg = [], []
for e in EP:
    L[f"eff_{e}"] = [u if u else p for u, p in zip(L[f"user_state_{e}"], L[f"{e}_proposed_state"])]
    for coh, g in L.groupby("cohort"):
        c = g[f"eff_{e}"].value_counts(); n = len(g); assessed = n - int(c.get("not_assessed", 0)); rep = int(c.get("reported", 0))
        rows.append(dict(cohort=coh, endpoint=e, papers=n, reported=rep, explicitly_not_performed=int(c.get("explicitly_not_performed", 0)), not_found_after_complete_review=int(c.get("not_found_after_complete_review", 0)), not_assessed=int(c.get("not_assessed", 0)),
                         reported_of_assessed=f"{rep}/{assessed}" if assessed else "n/a"))
    for _, r in L.iterrows():
        if r[f"user_state_{e}"] and (r[f"user_state_{e}"] == "reported") != (r[f"{e}_proposed_state"] == "reported"):
            chg.append(dict(pmid=r.pmid, candidate=r.candidate, endpoint=e, proposed=r[f"{e}_proposed_state"], user=r[f"user_state_{e}"], note=r.user_note))
pd.DataFrame(rows).to_csv(OUT / "endpoint_states_summary.csv", index=False); pd.DataFrame(chg, columns=["pmid", "candidate", "endpoint", "proposed", "user", "note"]).to_csv(OUT / "endpoint_changes_for_grading.csv", index=False)
read = (L.user_full_text_read.str.lower() == "yes").sum(); print(f"{len(L)} papers, {read} marked as read in full by the reader, {len(chg)} state changes affect 'reported'")
print(pd.DataFrame(rows).to_string())
