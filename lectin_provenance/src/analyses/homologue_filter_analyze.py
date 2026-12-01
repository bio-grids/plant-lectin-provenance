"""Homologue-filtered benchmark (md-analysis image): scenarios S0/S2/S3 x engines on the blinded control and the peptide-length sweep, shuffled-peptide controls and an ambiguous-decoy audit.

Engines: MMseqs2, ESM-2 (cosine), exhaustive Smith-Waterman, amino-acid-composition cosine, exact substring, reference-built profile HMM (rebuilt per source and scenario), Pfam HMM (not filterable).
Scenario filtering removes, for every query source, the reference entries listed in removal_lists.csv (S2: identity >= 50% and source coverage >= 70%; S3: identity >= 30% and coverage >= 50%).
Intervals: source-blocked bootstrap (2,000 draws; lectin blocks are 50% clusters).
Usage (repo root): python -m lectin_provenance.src.analyses.homologue_filter_analyze
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve

from workflows.lectin_common import BLUE, INK, MUTED, ORANGE, PURPLE, RED, TEAL, GOLD, ROOT, panel, paths, save_fig, save_table, dump_numbers

S = ROOT / "lectin_provenance/data/sequences"; V = S / "homologue_filter"; FIG, TAB = paths("lectin_provenance"); rng = np.random.default_rng(2026)
Z = np.load(V / "score_matrices.npz"); qids = [str(x) for x in Z["qids"]]; rids = [str(x) for x in Z["rids"]]; qi = {q: i for i, q in enumerate(qids)}; ri = {r: i for i, r in enumerate(rids)}
lab = pd.read_csv(S / "blinded_control_labels.csv"); fl = pd.read_csv(S / "fragment_study/fragment_labels.csv"); R = pd.read_csv(V / "removal_lists.csv")
ENG = ["mmseqs", "esm", "sw", "comp", "exact", "hmm_ref", "hmm_pfam"]
NAME = {"mmseqs": "MMseqs2", "esm": "ESM-2", "sw": "Smith–Waterman", "comp": "Composition cosine", "exact": "Exact substring", "hmm_ref": "HMM (reference-built)", "hmm_pfam": "HMM (Pfam)"}


def tbl(path):
    best = {}
    for l in open(path):
        if l[0] == "#":
            continue
        c = l.split(); sc = float(c[5]); best[c[0]] = sc if c[0] not in best else max(best[c[0]], sc)  # bit scores of short peptides are often negative and must keep their rank
    return best


def mm(path):
    best = {}
    for l in open(path):
        c = l.rstrip("\n").split("\t")
        if len(c) >= 8:
            best.setdefault(c[0], {})[c[1]] = max(float(c[7]), best.get(c[0], {}).get(c[1], 0.0))
    return best


MM = {}; [MM.update(mm(V / "mmseqs" / f"{n}.tsv")) for n in ("blinded", "fragments", "shuffled")]
HB = S / "hmm_baseline/scores"; H0 = {"ref": {**tbl(HB / "ref_blinded.tbl"), **tbl(HB / "ref_fragments.tbl"), **tbl(V / "hmm/S0_shuffled_ref.tbl")}, "pfam": {**tbl(HB / "pfam_blinded.tbl"), **tbl(HB / "pfam_fragments.tbl"), **tbl(V / "hmm/S0_shuffled_pfam.tbl")}}
HS = {}
for p in (V / "hmm").glob("S[23]_[A-Z0-9]*.tbl"):
    sc, src = p.stem.split("_", 1); HS[(sc, src)] = tbl(p)
# query table: all queries with source accession, label, block, mode/length
q = pd.concat([lab.assign(kind="blinded", length=lab.length_aa)[["query_id", "is_lectin", "source_accession", "cluster_50", "mode", "kind", "length"]],
               fl.assign(kind="fragment", mode="fragment")[["query_id", "is_lectin", "source_accession", "cluster_50", "mode", "kind", "length"]]], ignore_index=True)
sh = fl.assign(query_id="SHUF_" + fl.query_id, kind="shuffled", mode="shuffled")[["query_id", "is_lectin", "source_accession", "cluster_50", "mode", "kind", "length"]]; q = pd.concat([q, sh], ignore_index=True)
q["block"] = np.where(q.is_lectin == 1, "P" + q.cluster_50.fillna(q.source_accession).astype(str), "D" + q.source_accession.astype(str))
rem = {sc: R[R.scenario == sc].groupby("source_accession").ref_id.apply(set).to_dict() for sc in ("S2", "S3")}; rem["S0"] = {}


def scores(sc):
    out = {e: np.zeros(len(q)) for e in ENG}
    for k, r in enumerate(q.itertuples()):
        i = qi[r.query_id]; drop = rem[sc].get(r.source_accession, set()); mask = np.ones(len(rids), bool)
        for d in drop:
            mask[ri[d]] = False
        if not mask.any():
            continue
        out["sw"][k] = Z["sw"][i][mask].max(); out["comp"][k] = Z["comp"][i][mask].max(); out["exact"][k] = float(Z["exact"][i][mask].max())
        out["esm"][k] = np.nanmax(Z["esm"][i][mask]) if not np.isnan(Z["esm"][i]).all() else np.nan
        out["mmseqs"][k] = max([b for t, b in MM.get(r.query_id, {}).items() if t not in drop], default=0.0)
        key = (sc, r.source_accession); hh = HS.get(key) if sc != "S0" else None
        out["hmm_ref"][k] = (hh if hh is not None else H0["ref"]).get(r.query_id, 0.0); out["hmm_pfam"][k] = H0["pfam"].get(r.query_id, 0.0)
    return pd.DataFrame(out)


SC = {s: scores(s) for s in ("S0", "S2", "S3")}


def tpr_at(y, s, f=0.05):
    a, b, _ = roc_curve(y, s); return float(np.interp(f, a, b))


def blocked(sub, cols, n=2000):
    pb = sorted(sub[sub.is_lectin == 1].block.unique()); nb = sorted(sub[sub.is_lectin == 0].block.unique()); g = {b: np.where(sub.block.values == b)[0] for b in pb + nb}; y = sub.is_lectin.values
    A = {c: [] for c in cols}
    for _ in range(n):
        sel = np.concatenate([g[x] for x in list(rng.choice(pb, len(pb))) + list(rng.choice(nb, len(nb)))])
        if len(np.unique(y[sel])) < 2:
            continue
        for c in cols:
            A[c].append(roc_auc_score(y[sel], sub[c].values[sel]))
    return {c: (round(float(np.percentile(v, 2.5)), 3), round(float(np.percentile(v, 97.5)), 3), np.array(v)) for c, v in A.items()}


def evaluate(df, label, cols):
    d = df.reset_index(drop=True); bs = blocked(d, cols); rows = []
    for c in cols:
        s = d[c].values; ok = ~np.isnan(s)
        if ok.sum() < len(s) or len(np.unique(d.is_lectin.values[ok])) < 2:
            continue
        a = roc_auc_score(d.is_lectin, s); dm = (bs[c][2] - bs["mmseqs"][2]) if c != "mmseqs" else None
        rows.append(dict(group=label, engine=NAME[c], n=len(d), auroc=round(a, 3), lo=bs[c][0], hi=bs[c][1], ap=round(average_precision_score(d.is_lectin, s), 3), tpr5=round(tpr_at(d.is_lectin.values, s), 3),
                         no_hit=round(float((s == 0).mean()), 3), d_vs_mmseqs=None if dm is None else round(a - roc_auc_score(d.is_lectin, d.mmseqs), 3), d_lo=None if dm is None else round(float(np.percentile(dm, 2.5)), 3),
                         d_hi=None if dm is None else round(float(np.percentile(dm, 97.5)), 3)))
    return rows


# ---------------------------------------------------------------- reference remaining per source
rows = []
for sc in ("S0", "S2", "S3"):
    left = [len(rids) - len(rem[sc].get(a, ())) for a in lab[lab["mode"] == "full"].source_accession]
    rows.append(dict(scenario=sc, median_reference_entries_left=int(np.median(left)), minimum=int(min(left)), sources_with_removal=sum(1 for a in set(lab.source_accession) if a in rem[sc])))
REF = pd.DataFrame(rows); save_table(REF, TAB, "homologue_filter_reference_left")
# ---------------------------------------------------------------- blinded control by scenario
allrows = []; idx_b = q.index[q.kind == "blinded"]
COLS = ["mmseqs", "esm", "sw", "comp", "hmm_ref", "hmm_pfam"]
for sc in ("S0", "S2", "S3"):
    d = pd.concat([q.loc[idx_b].reset_index(drop=True), SC[sc].loc[idx_b].reset_index(drop=True)], axis=1)
    for r in evaluate(d, f"{sc}: all 150 blinded queries", COLS):
        allrows.append(dict(scenario=sc, **r))
B = pd.DataFrame(allrows); save_table(B, TAB, "homologue_filtered_blinded")
# ---------------------------------------------------------------- peptide sweep by length (real fragments), per scenario
sweep = []; idx_f = q.index[q.kind == "fragment"]
for sc in ("S0", "S2", "S3"):
    d_all = pd.concat([q.loc[idx_f].reset_index(drop=True), SC[sc].loc[idx_f].reset_index(drop=True)], axis=1)
    for L, g in d_all.groupby("length"):
        for r in evaluate(g, str(L), ["mmseqs", "esm", "sw", "comp", "exact", "hmm_ref", "hmm_pfam"]):
            sweep.append(dict(scenario=sc, length=int(L), **r))
SW_ = pd.DataFrame(sweep); save_table(SW_, TAB, "homologue_filtered_sweep")
# ---------------------------------------------------------------- shuffled controls (S0): AUROC of real vs shuffled peptides per length
idx_s = q.index[q.kind == "shuffled"]; sh_rows = []; d_s = pd.concat([q.loc[idx_s].reset_index(drop=True), SC["S0"].loc[idx_s].reset_index(drop=True)], axis=1)
for L, g in d_s.groupby("length"):
    for r in evaluate(g, str(L), ["mmseqs", "sw", "comp", "exact", "hmm_ref", "hmm_pfam"]):
        sh_rows.append(dict(length=int(L), **r))
SH = pd.DataFrame(sh_rows); real = SW_[SW_.scenario == "S0"][["length", "engine", "auroc"]].rename(columns={"auroc": "auroc_real"})
SH = SH.rename(columns={"auroc": "auroc_shuffled", "lo": "lo_shuffled", "hi": "hi_shuffled"}).merge(real, on=["length", "engine"], how="left"); save_table(SH[["length", "engine", "n", "auroc_real", "auroc_shuffled", "lo_shuffled", "hi_shuffled", "no_hit"]], TAB, "shuffled_peptide_controls")
# ---------------------------------------------------------------- ambiguous decoys
sw0 = pd.read_csv(V / "source_vs_reference_sw.csv"); best = sw0.sort_values("sw_score", ascending=False).groupby("source_accession").first().reset_index()
sources = lab[lab["mode"] == "full"][["source_accession", "is_lectin", "source_group", "length_aa"]]; best = best.merge(sources, on="source_accession")
amb = R[(R.scenario == "S2")].groupby("source_accession").agg(n_removed_s2=("ref_id", "size"), max_ident=("ident_pct", "max")).reset_index()
best = best.merge(amb, on="source_accession", how="left").fillna({"n_removed_s2": 0}); best["ambiguous_under_S2"] = best.n_removed_s2 > 0
save_table(best[["source_accession", "is_lectin", "source_group", "length_aa", "ref_id", "sw_score", "ident_pct", "src_cov_pct", "n_removed_s2", "ambiguous_under_S2"]].sort_values(["is_lectin", "ambiguous_under_S2"], ascending=[True, False]), TAB, "source_homology_audit")
amb_dec = set(best[(best.is_lectin == 0) & best.ambiguous_under_S2].source_accession); amb_lec = set(best[(best.is_lectin == 1) & best.ambiguous_under_S2].source_accession)
rows = []
for sc in ("S0", "S2", "S3"):
    d = pd.concat([q.loc[idx_b].reset_index(drop=True), SC[sc].loc[idx_b].reset_index(drop=True)], axis=1)
    for lab_, dd in (("all decoys", d), ("excluding ambiguous decoys", d[~d.source_accession.isin(amb_dec)])):
        for r in evaluate(dd, lab_, ["mmseqs", "esm", "sw", "hmm_ref"]):
            rows.append(dict(scenario=sc, **r))
DA = pd.DataFrame(rows); save_table(DA, TAB, "decoy_audit_sensitivity")
dump_numbers(dict(n_ambiguous_decoys=len(amb_dec), ambiguous_decoys=sorted(amb_dec), n_lectin_sources_with_S2_homologue=len(amb_lec), reference_left=REF.to_dict("records")), TAB, "homologue_filter_numbers")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(REF.to_string()); print(B.pivot_table(index="engine", columns="scenario", values="auroc").round(3).to_string()); print(DA.pivot_table(index=["group", "engine"], columns="scenario", values="auroc").round(3).to_string())
print(SW_.pivot_table(index=["scenario", "engine"], columns="length", values="auroc").round(2).to_string()); print(SH.round(3).to_string()); print(len(amb_dec), len(amb_lec))
# the figure is drawn by homologue_filter_figure.py from the saved tables
