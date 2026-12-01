"""Agreement between the second reader's blinded form and the first curator's key: percent agreement, Cohen's kappa, class counts and a disagreement log.

Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.adjudication_agreement [path_to_completed_form.csv]
Fields compared: the eight endpoint states, the preparation-linkage level and the evidence grade. Empty reader cells are excluded from that field and counted as 'not filled'.
Kappa is reported per field and, for the endpoint states, pooled over fields; with few papers per field, read it with the counts and the percent agreement.
"""
import sys

import pandas as pd
from sklearn.metrics import cohen_kappa_score

from workflows.lectin_common import ROOT

OUT = ROOT / "lectin_provenance/adjudication"
COLLAPSE = "--collapse" in sys.argv; args = [a for a in sys.argv[1:] if not a.startswith("--")]; SUF = "_collapsed" if COLLAPSE else ""
form = pd.read_csv(args[0] if args else OUT / "adjudication_form_blinded.csv", dtype=str).fillna("")
key = pd.read_csv(OUT / "adjudication_key_first_curator.csv", dtype=str).fillna("")
M = form.merge(key, on=["form_id", "pmid"], suffixes=("_reader", "_key")); fields = [c[:-len("_reader")] for c in M.columns if c.endswith("_reader") and c.startswith(("state_", "preparation_", "evidence_"))]
if COLLAPSE:      # reported / not reported (explicitly not performed or not found after complete review) / not assessed
    for c in [c for c in M.columns if c.startswith("state_")]:
        M[c] = M[c].replace({"explicitly_not_performed": "not_reported", "not_found_after_complete_review": "not_reported"})
rows, log, pooled_r, pooled_k = [], [], [], []
for f in fields:
    r, k = M[f + "_reader"].str.strip(), M[f + "_key"].str.strip(); ok = r != ""
    n = int(ok.sum())
    if n == 0:
        rows.append(dict(field=f, n=0, agreement_pct=None, kappa=None, not_filled=len(M))); continue
    agree = float((r[ok] == k[ok]).mean() * 100); kap = cohen_kappa_score(k[ok], r[ok]) if len(set(k[ok]) | set(r[ok])) > 1 else float("nan")
    rows.append(dict(field=f, n=n, agreement_pct=round(agree, 1), kappa=None if pd.isna(kap) else round(float(kap), 3), not_filled=int((~ok).sum()), reader_classes=dict(r[ok].value_counts()), key_classes=dict(k[ok].value_counts())))
    for _, x in M[ok & (r != k)].iterrows():
        log.append(dict(form_id=x.form_id, pmid=x.pmid, field=f, reader=x[f + "_reader"], first_curator=x[f + "_key"], resolution="", resolved_by_and_date=""))
    if f.startswith("state_"):
        pooled_r += list(r[ok]); pooled_k += list(k[ok])
res = pd.DataFrame(rows); res.to_csv(OUT / f"agreement_by_field{SUF}.csv", index=False); pd.DataFrame(log, columns=["form_id", "pmid", "field", "reader", "first_curator", "resolution", "resolved_by_and_date"]).to_csv(OUT / f"disagreement_log{SUF}.csv", index=False)
pk = cohen_kappa_score(pooled_k, pooled_r) if pooled_r and len(set(pooled_k) | set(pooled_r)) > 1 else float("nan")
print(res.drop(columns=[c for c in ("reader_classes", "key_classes") if c in res]).to_string()); print("pooled endpoint-state kappa:", None if pd.isna(pk) else round(float(pk), 3), "; disagreements:", len(log))
