"""Endpoint evidence ledger with four explicit states, pre-filled from the registry sheet and the full-text evidence table.

States:  reported | explicitly_not_performed | not_found_after_complete_review | not_assessed
  * a paper in the full-text evidence table (display table 6, curated from complete text) supplies all four states;
  * a paper known only from the registry sheet supplies 'reported' where the sheet records a value and 'not_assessed' otherwise (a blank there is not evidence of absence);
  * the columns user_full_text_read / user_state_<endpoint> / user_note are left empty for the person who reads the paper; endpoint_ledger_recompute.py applies them.
Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.build_evidence_ledger
"""
from __future__ import annotations

import re

import pandas as pd

from workflows.lectin_common import ROOT

STUDY = ROOT / "lectin_provenance"; T = STUDY / "outputs/tables"; TV = STUDY / "outputs/article_tables"; OUT = STUDY / "evidence_ledger"; OUT.mkdir(exist_ok=True)
papers = pd.read_csv(T / "bd_lectin_papers.csv", dtype=str).set_index("pmid"); sheet = pd.read_csv(T / "independent_group_endpoints.csv", dtype=str).set_index("pmid")
ft = pd.read_csv(TV / "fulltext_evidence_12_papers.csv", dtype=str); ov = pd.read_csv(TV / "endpoint_fulltext_overrides.csv", dtype=str)
for r in ov.itertuples():
    sheet.loc[str(r.pmid), r.field] = r.value
ENDPOINTS = ["eac_in_vitro", "human_cell_lines", "eac_in_vivo", "potency", "normal_cell_control", "normal_animal_comparison", "inhibiting_sugars", "sugar_blocks_cancer_endpoint"]
FT_COL = {"eac_in_vitro": "EAC in vitro", "human_cell_lines": "Human cell lines tested", "eac_in_vivo": "EAC in vivo", "normal_cell_control": "Normal mammalian cell control", "normal_animal_comparison": "Normal-animal comparison",
          "inhibiting_sugars": "HA-inhibiting sugars", "sugar_blocks_cancer_endpoint": "Sugar blocking of cancer endpoint"}
SH_COL = {"eac_in_vitro": "eac_in_vitro", "human_cell_lines": "human_cell_lines", "eac_in_vivo": "eac_in_vivo", "potency": "potency_ic50_lc50", "normal_cell_control": "normal_cell_control", "inhibiting_sugars": "agglutination_inhibition_sugars",
          "sugar_blocks_cancer_endpoint": "sugar_blocking_of_cancer_endpoint"}
CAND = {"KRL-2": "KRL2", "Pea lectin": "PEA"}
# paper label in the full-text table -> PMID (matched by candidate and year against the registry)
FT_PMID = {("KRL-2", "Ahmed et al. 2017"): "28461165", ("KRL", "Rashel Kabir et al. 2011"): "21707523", ("KRL", "Islam et al. 2019"): "31505204", ("GDL", "Ahsanul Kabir et al. 2019"): "30521911", ("MOSL", "Asaduzzaman et al. 2018"): "29037871",
           ("AGL", "Hasan et al. 2021"): "33878355", ("TDSL", "Islam et al. 2021"): "33817805", ("NNTL", "Kabir et al. 2011"): "21291421", ("Pea lectin", "Kabir et al. 2013"): "23867650", ("MCL", "Kabir et al. 2014"): "25542240?",
           ("STL", "Kabir et al. 2016"): "26733170", ("TCSL", "Rashel Kabir et al. 2012"): "22185504"}


def state_ft(v):
    v = "" if pd.isna(v) else str(v).strip(); lv = v.lower()
    if not v:
        return "not_assessed"
    if lv.startswith("not performed") or lv.startswith("not tested") or lv.startswith("none"):
        return "explicitly_not_performed"
    if lv.startswith("not found") or lv.startswith("not reported") or lv.startswith("not repeated"):
        return "not_found_after_complete_review"
    if lv.startswith("not extracted"):
        return "not_assessed"
    return "reported"


def state_sheet(v):
    v = "" if pd.isna(v) else str(v).strip(); lv = v.lower()
    if lv in ("true",) or (v and lv not in ("false", "nan") and not lv.startswith("not_verified")):
        return "reported"
    return "not_assessed"


rows = []; ftp = {}
for r in ft.itertuples(index=False):
    key = (r.Lectin, r.Paper); pm = FT_PMID[key]; ftp[pm.rstrip("?")] = (r, pm.endswith("?"))
pmids = list(dict.fromkeys(list(sheet.index) + list(ftp)))
for pm in pmids:
    p = papers.loc[pm] if pm in papers.index else None; s = sheet.loc[pm] if pm in sheet.index else None; f, flag = ftp.get(pm, (None, False))
    row = dict(pmid=pm, candidate=(p.candidate_id if p is not None else ""), cohort=(s.cohort if s is not None else "bd"), year=(p.year if p is not None else ""), first_authors=(p.authors[:60] if p is not None else ""), title=(p.title[:110] if p is not None else ""),
               doi=(p.doi if p is not None else ""), registry_record_text=("full text (curated)" if f is not None else "registry text"), mapping_note=("full-text table paper 'MCL Kabir 2014' may be 24449374 (2014) instead; confirm" if flag else ""))
    row["in_registry_sheet"] = s is not None; row["in_fulltext_table"] = f is not None
    for e in ENDPOINTS:
        sv = s[SH_COL[e]] if (s is not None and e in SH_COL) else None; fv = getattr(f, FT_COL[e].replace(" ", "_"), None) if False else (f[ft.columns.get_loc(FT_COL[e])] if (f is not None and e in FT_COL) else None)
        ss = state_sheet(sv) if sv is not None else "not_assessed"; fs = state_ft(fv) if (f is not None and e in FT_COL) else None
        row[f"{e}_registry_value"] = "" if sv is None or pd.isna(sv) else sv; row[f"{e}_fulltext_value"] = "" if fv is None or pd.isna(fv) else fv
        row[f"{e}_proposed_state"] = fs if fs is not None else ss
        row[f"{e}_discrepancy"] = bool(s is not None and fs is not None and e in SH_COL and ((ss == "reported") != (fs == "reported")))
    for e in ENDPOINTS:
        row[f"user_state_{e}"] = ""
    row["user_full_text_read"] = ""; row["user_note"] = ""
    rows.append(row)
L = pd.DataFrame(rows); L.to_csv(OUT / "endpoint_ledger.csv", index=False)
# worksheet for the reader: one line per open question (not assessed, discrepancy or mapping note)
q = []
for r in L.itertuples(index=False):
    d = r._asdict()
    for e in ENDPOINTS:
        if d[f"{e}_proposed_state"] == "not_assessed" or d[f"{e}_discrepancy"]:
            q.append(dict(pmid=d["pmid"], candidate=d["candidate"], cohort=d["cohort"], endpoint=e, current_state=d[f"{e}_proposed_state"], registry_value=d[f"{e}_registry_value"], fulltext_value=d[f"{e}_fulltext_value"],
                          why=("registry and full-text table disagree" if d[f"{e}_discrepancy"] else "no state beyond the registry record"), your_state="", your_value_or_quote="", page_or_section=""))
Q = pd.DataFrame(q); Q.to_csv(OUT / "open_questions_worksheet.csv", index=False)
summ = L.melt(id_vars=["pmid", "cohort"], value_vars=[f"{e}_proposed_state" for e in ENDPOINTS], var_name="endpoint", value_name="state").assign(endpoint=lambda d: d.endpoint.str.replace("_proposed_state", "")).groupby(["cohort", "endpoint", "state"]).size().unstack(fill_value=0)
summ.to_csv(OUT / "state_counts_current.csv"); pd.set_option("display.width", 250)
print(len(L), "papers;", int(L.in_fulltext_table.sum()), "with full-text table rows;", len(Q), "open questions;", int(sum(L[f"{e}_discrepancy"].sum() for e in ENDPOINTS)), "discrepancies"); print(summ.to_string())
