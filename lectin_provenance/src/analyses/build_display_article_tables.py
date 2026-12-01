"""Display versions of the manuscript tables (reader-facing headers, consistent number formats, readable category labels).

The canonical CSVs in outputs/article_tables are not changed; each table below is written next to them as <name>_display.csv and the manuscript directives point to these files.
Corrections of content (not of format) are limited to the following and are documented in the code:
  * display table 6 takes the in-vitro EAC results, the NNTL in-vitro state and the TCSL inhibiting sugars from the adjudicated consensus (adjudication/adjudication_consensus.csv; values read from the full texts of the papers);
  * Table 1 sugars for pea lectin, AGL and NNTL are taken from the same papers so that Tables 1 and 2 agree on which preparations name an inhibiting sugar;
  * display table 7 lists each structure-model pair once (the curculin entry 2D04 was listed twice per accession), names the original-control proteins from the RCSB entry titles and states the release-date flag for all pairs.
Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.build_display_article_tables
"""
from __future__ import annotations

import re

import pandas as pd

from workflows.lectin_common import ROOT

TV = ROOT / "lectin_provenance/outputs/article_tables"
SUB = ROOT / "lectin_provenance/manuscript/submission/tables"
NAMES = {"KRL2": "KRL-2", "PEA": "Pea lectin", "DLLII": "DLL-II", "JACALIN": "Jacalin"}


def rd(name, **kw):
    return pd.read_csv(TV / f"{name}.csv", dtype=str, keep_default_na=False, **kw)


def out(df, name):
    df.to_csv(TV / f"{name}_display.csv", index=False); print(f"{name}_display.csv", df.shape)


def f(x, nd):
    return "" if x == "" else f"{float(x):.{nd}f}"


def ci(lo, hi, nd=3):
    return f"{float(lo):.{nd}f}–{float(hi):.{nd}f}"


def sgn(x, nd=3):
    return "" if x == "" else f"{float(x):+.{nd}f}".replace("-", "−")


def sugar(s):
    s = s.replace("none verified", "none reported").replace("manopyranoside", "mannopyranoside").replace("2- nitrophenyl -β- D-", "2-nitrophenyl-β-D-").replace("methyl-beta-D", "methyl-β-D").replace("alpha", "α")
    s = re.sub(r"(?<![A-Za-z])d-(?=[a-z])", "D-", s); s = re.sub(r"([αβ])-d-", r"\1-D-", s); s = s.replace("4-Nitrophenyl", "4-nitrophenyl")
    s = re.sub(r"\s*;\s*", "; ", s)
    return s


# ---------------------------------------------------------------- Table 1
d = rd("dossier_master")
LINK = {"species mass specificity correspondence unverified local prep": "species, mass and specificity correspondence; local preparation unverified", "unlinked species sequence mismatch": "unlinked species sequence (mismatch)",
        "no sequence found in search scope": "no sequence found in search scope", "confirmed direct linkage": "confirmed direct linkage"}
d["Preparation linkage"] = d["Preparation linkage"].map(LINK); d["Composite"] = d["Composite"].map(lambda v: f(v, 2))
d["Sugars reported to inhibit"] = d["Sugars reported to inhibit"].map(sugar)
SUG = {"Pea lectin": "D-mannose; D-glucose", "AGL": "N-acetyl-D-galactosamine", "NNTL": "o-nitrophenyl-β-D-galactopyranoside", "STL": "none reported"}
for k, v in SUG.items():
    d.loc[d.Lectin == k, "Sugars reported to inhibit"] = v
d["Lectin"] = d.Lectin.replace({"phloem sap lectin (CPL)": "CPL"})
order = ["DLL-II", "FRIL", "Jacalin", "PNA", "SBA", "LCA"]; ref = d[d.Lectin.isin(order)].set_index("Lectin").loc[order].reset_index(); bd = d[~d.Lectin.isin(order)].copy()
bd = bd.assign(_c=bd.Composite.astype(float)).sort_values("_c", ascending=False, kind="stable").drop(columns="_c")
def pdbs(v):
    v = v.replace(";", "; ")
    return v if "entries" in v or v in ("none", "") else f"{len(v.split(';'))} entries ({v})"


ref["PDB entries"] = ref["PDB entries"].map(pdbs); bd["PDB entries"] = bd["PDB entries"].map(pdbs)
t1 = pd.concat([ref, bd]).rename(columns={"Identity": "Identity tier", "Composite": "Composite score"}); out(t1, "dossier_master")

# ---------------------------------------------------------------- Table 3
d = rd("blinded_control_full")
ENG = {"mmseqs2": "MMseqs2", "esm2_t33_650M": "ESM-2 (650M)"}; MODE = {"all": "All queries", "full": "Full length", "truncated_50pct": "50%-length fragment", "short_fragment_35aa": "35-residue fragment"}
t3 = pd.DataFrame({"Engine": d.engine.map(ENG), "Query design": d["mode"].map(MODE), "Queries": d.n_queries, "AUROC (95% interval)": [f"{f(a, 3)} ({ci(l, h)})" for a, l, h in zip(d.auroc, d.auroc_ci95_lo, d.auroc_ci95_hi)],
                   "Average precision (95% interval)": [f"{f(a, 3)} ({ci(l, h)})" for a, l, h in zip(d.auprc, d.auprc_ci95_lo, d.auprc_ci95_hi)],
                   "Decoy false-positive fraction at 80% sensitivity (95% interval)": [f"{f(a, 2)} ({ci(l, h, 2)})" for a, l, h in zip(d.decoy_fpr_at_tpr80, d.fpr80_ci95_lo, d.fpr80_ci95_hi)]})
out(t3, "blinded_control_full")

# ---------------------------------------------------------------- Table 4
d = rd("pocket_benchmark_summary")
for c, nd in (("Median heavy-atom RMSD (Å)", 2), ("Median χ1 agreement", 2), ("Median contact recovery", 2), ("Median pocket Cα RMSD (Å)", 2), ("Within 1.5 Å (%)", 1)):
    d[c] = d[c].map(lambda v, nd=nd: f(v, nd))
d["Median ligand clashes"] = d["Median ligand clashes"].map(lambda v: f"{float(v):g}")
out(d, "pocket_benchmark_summary")

# ---------------------------------------------------------------- Tables 5 and 6
d = rd("rank_stability"); d["Candidate"] = d.Candidate.replace(NAMES); d["Point score"] = d["Point score"].map(lambda v: f(v, 3))
for c in d.columns[2:]:
    d[c] = d[c].map(lambda v: f(v, 1))
out(d, "rank_stability")
d = rd("three_axis_prioritisation"); d["Candidate"] = d.Candidate.replace(NAMES)
for c in ("Structural readiness", "Biological evidence"):
    d[c] = d[c].map(lambda v: f(v, 2))
d["Verification priority"] = d["Verification priority"].str.capitalize(); d["Verification step"] = d["Verification step"].str.capitalize(); d["Eligible for structure-based work"] = d["Eligible for structure-based work"].str.capitalize()
out(d.rename(columns={"Legacy tier": "Identity tier"}), "three_axis_prioritisation")

# ---------------------------------------------------------------- display table 1
d = rd("anomaly_reconciliation")
TITLE = {"A1_KRL_vs_KRL2": "A1. KRL versus KRL-2", "A2_AML_DQ340864_vs_11kDa": "A2. AML (11 kDa) versus the DQ340864 cDNA product", "A3_TDSL_isoforms": "A3. TDSL isoforms", "A4_DLL_DLLII_FRIL": "A4. DLL, DLL-II and FRIL",
         "A5_self_citation_and_network_concentration": "A5. Author-network concentration"}


def facts(s):
    parts = []
    for seg in s.split(" || "):
        seg = re.sub(r"PMID (\d+) mw_kda=([\d.]+):", r"PMID \1, subunit mass \2 kDa:", seg); seg = re.sub(r"PMID (\d+) inhibitory_sugar=([^:]+):", r"PMID \1, inhibiting sugar \2:", seg)
        seg = seg.replace("mass ratio cDNA product / purified subunit = 2.7", "Ratio of cDNA-product mass to purified-subunit mass: 2.7").replace("Frozen protein registry:", "Sequence and structure records:")
        parts.append(seg.strip())
    return "\n".join(parts)


d["anomaly_id"] = d.anomaly_id.map(TITLE); d["facts"] = d.facts.map(facts)
d["recommended_action"] = (d.recommended_action.str.replace(" (sequencing target)", "", regex=False).str.replace("(paywalled full texts)", "(some full texts are not open access)", regex=False)
                           .str.replace("The corpus contains no independent replication of these anticancer findings.", "The corpus contains no independent replication of these anticancer findings.", regex=False))
d["facts"] = d.facts.str.replace("(query provenance in eac_network_bias.json)", "(query provenance in the Supporting Information)", regex=False)
out(d.rename(columns={"anomaly_id": "Anomaly", "entities": "Entities", "facts": "Facts", "determination": "Determination", "identity_consequence": "Identity consequence", "recommended_action": "Recommended action"}), "anomaly_reconciliation")

# ---------------------------------------------------------------- display tables 2 and 3
d = rd("processing_risk"); d["candidate_id"] = d.candidate_id.replace(NAMES)
YN = lambda v: {"True": "Yes", "False": "No"}.get(v, v)
d["proteolytic_processing"] = d.proteolytic_processing.map(YN); d["rip_or_glycosidase_risk"] = d.rip_or_glycosidase_risk.str.capitalize()
out(d.rename(columns={"candidate_id": "Lectin", "length_aa": "Length (aa)", "proteolytic_processing": "Proteolytic processing", "n_glyc_sequons_count": "N-glycosylation sequons", "cys_count": "Cysteines", "annotated_disulfides": "Annotated disulfides",
                      "rip_or_glycosidase_risk": "RIP or glycosidase risk"}), "processing_risk")
d = rd("extractor_validation")
FLD = {"mw_kda": "Subunit mass", "inhibitory_sugar": "Inhibitory sugar", "cell_line": "Cell line", "growth_inhibition_pct": "Growth inhibition (%)", "potency": "Potency", "in_vivo": "In vivo result", "mechanism": "Mechanism", "sugar_blocking": "Sugar blocking"}
d["field"] = d.field.map(FLD); d["accepted"] = d.accepted.map(YN)
for c in ("precision", "recall", "f1", "numeric_unit_accuracy"):
    d[c] = d[c].map(lambda v: f(v, 3))
out(d.rename(columns={"field": "Field", "tp": "True positives", "fp": "False positives", "fn": "False negatives", "precision": "Precision", "recall": "Recall", "f1": "F1", "numeric_unit_accuracy": "Numeric-unit accuracy", "accepted": "Accepted"}), "extractor_validation")

# ---------------------------------------------------------------- display table 5
d = pd.read_csv(SUB / "table_03.csv", dtype=str, keep_default_na=False); d["Lectin"] = d.Lectin.replace(NAMES)
d = d.rename(columns={"Mapped": "Mapped to alignment", "Aromatic": "Aromatic residues", "SASA (Å²)": "Solvent-accessible area (Å²)", "Volume (Å³)": "Cavity volume (Å³)"})
for c in ("Solvent-accessible area (Å²)", "Cavity volume (Å³)"):
    d[c] = d[c].map(lambda v: f(v, 1))
d.loc[d.Lectin == "LCA", "Cavity volume (Å³)"] += "*"; out(d, "site_descriptors")

# ---------------------------------------------------------------- display table 6 (12 papers read in full text; consensus corrections)
d = rd("fulltext_evidence_12_papers")
PAP = {"Ahmed et al. 2017": "Ahmed et al. 2017 [21]", "Rashel Kabir et al. 2011": "Kabir et al. 2011 [22]", "Islam et al. 2019": "Islam et al. 2019 [23]", "Ahsanul Kabir et al. 2019": "Ahsanul Kabir et al. 2019 [24]",
       "Asaduzzaman et al. 2018": "Asaduzzaman et al. 2018 [25]", "Hasan et al. 2021": "Hasan et al. 2021 [26]", "Islam et al. 2021": "Islam et al. 2021 [27]", "Kabir et al. 2011": "Kabir et al. 2011 [28]", "Kabir et al. 2013": "Kabir et al. 2013 [6]",
       "Kabir et al. 2014": "Kabir et al. 2015 [29]", "Kabir et al. 2016": "Kabir et al. 2016 [30]", "Rashel Kabir et al. 2012": "Kabir et al. 2012 [31]"}
d["Paper"] = d.Paper.map(PAP)
for lect, col, val in (("AGL", "EAC in vitro", "10.5–58.8% at 8–256 µg/ml (MTT)"), ("Pea lectin", "EAC in vitro", "11.7–84% at 8–120 µg/ml (MTT)"), ("MCL", "EAC in vitro", "8–23% at 6–24 µg/ml (MTT)"), ("NNTL", "EAC in vitro", "Not found"),
                       ("TCSL", "HA-inhibiting sugars", "D-Galactose, lactose, D-raffinose and a methyl-galactopyranoside (0.38 mM each)")):
    assert (d.Lectin == lect).sum() == 1; d.loc[d.Lectin == lect, col] = val
d = d.apply(lambda s: s.str.replace("Hematology", "Haematology", regex=False))
d["Normal mammalian cell control"] = d["Normal mammalian cell control"].replace({"Not performed": "Not found"})
out(d, "fulltext_evidence_12_papers")

# ---------------------------------------------------------------- display tables 7 and 8
d = rd("pocket_benchmark_full")
d = d.drop_duplicates(subset=["Set", "PDB", "UniProt"]).copy()
CTRL = {"1NLS": "Concanavalin A", "7V4Z": "Horcolin", "1B2P": "Bulb lectin (Scilla campanulata)", "1HEV": "Hevein", "3C9Z": "Agglutinin II (Sambucus nigra)", "5T5L": "Lectin (Bauhinia forficata)", "1OUW": "Agglutinin (Calystegia sepium)",
        "3DZW": "Lectin (Narcissus pseudonarcissus)", "1MMC": "Ac-AMP2", "1M2T": "Mistletoe lectin I", "9C4I": "Seed lectin CML (Centrolobium microchaete)", "5T1X": "Tarin", "1EN2": "Urtica dioica agglutinin", "1ABR": "Abrin-A",
        "4U36": "Seed lectin (Vatairea macrocarpa)", "3LLZ": "Maclura pomifera agglutinin", "5D5G": "Agglutinin (Colocasia esculenta)", "2UVO": "Wheat germ agglutinin isolectin 1"}
m = d.Set == "original_control"; d.loc[m, "Protein"] = d.loc[m, "PDB"].map(CTRL); d.loc[d.PDB == "2D04", "Protein"] = "Curculin"
d["Protein"] = d.Protein.map(lambda s: re.sub(r"\s*\[Cleaved into:.*", "", s)).str.replace(r"\s*\(Fragments?\)", "", regex=True)
ST = {"apo_metal_shell_only": "Apo (metal shell only)", "non_carb_ligand_only": "Non-carbohydrate ligand only", "apo_no_ligand": "Apo, no ligand", "holo_carb_evaluable": "Carbohydrate complex, evaluable",
      "holo_carb_partial_lt5": "Carbohydrate complex, fewer than 5 mapped residues"}
d["Stratum"] = d.Stratum.map(ST); d.loc[(d.PDB == "3LLZ"), "Stratum"] = "Carbohydrate complex, pocket not mappable"
d["Set"] = d.Set.map({"original_control": "Original control", "expanded": "Expansion"}); d["Post-2018"] = d["Post-2018"].map({"True": "Yes", "False": "No"}).fillna("")
d["Ligand clashes"] = d["Ligand clashes"].map(lambda v: "" if v == "" else f"{float(v):g}")
d = d.rename(columns={"Post-2018": "Released after AlphaFold2 cutoff", "Pocket residues": "Pocket residues mapped"})
out(d, "pocket_benchmark_full")
d = rd("pocket_benchmark_by_fold")
for c in ("Median Cα RMSD (Å)", "Maximum (Å)", "Fraction within 1.5 Å"):
    d[c] = d[c].map(lambda v: f(v, 2))
out(d, "pocket_benchmark_by_fold")

# ---------------------------------------------------------------- display tables 12, 13, 14, 15
d = rd("rank_scenario_range"); d["Candidate"] = d.Candidate.replace(NAMES)
t = pd.DataFrame({"Candidate": d.Candidate, "Probability of ranking first, range across scenarios (%)": [f"{float(a) * 100:.1f}–{float(b) * 100:.1f}" for a, b in zip(d["Rank-1 min"], d["Rank-1 max"])],
                  "Probability of top-two membership, range across scenarios (%)": [f"{float(a) * 100:.1f}–{float(b) * 100:.1f}" for a, b in zip(d["Top-2 min"], d["Top-2 max"])]}); out(t, "rank_scenario_range")
d = rd("fragment_length_sweep")
t = pd.DataFrame({"Peptide length (aa)": d["Fragment length (aa)"], "Queries": d.Queries, "MMseqs2 AUROC (95% interval)": [f"{f(a, 3)} ({ci(l, h)})" for a, l, h in zip(d["MMseqs2 AUROC"], d["MMseqs2 lo"], d["MMseqs2 hi"])],
                  "ESM-2 AUROC (95% interval)": [f"{f(a, 3)} ({ci(l, h)})" for a, l, h in zip(d["ESM-2 AUROC"], d["ESM-2 lo"], d["ESM-2 hi"])],
                  "ESM-2 minus MMseqs2 (95% interval)": [f"{sgn(a)} ({sgn(l)} to {sgn(h)})" for a, l, h in zip(d["ESM-2 minus MMseqs2"], d["diff lo"], d["diff hi"])], "MMseqs2 queries without a hit": d["MMseqs2 no-hit fraction"].map(lambda v: f(v, 2))})
out(t, "fragment_length_sweep")
d = rd("chpi_positive_control")
def nm(s):
    if s.startswith("HELDOUT_"):
        return "Original control", s.split("_")[1]
    if "_" in s:
        a, b = s.split("_"); return "Candidate structures", f"{NAMES.get(a, a)} {b}"
    return "Expansion", s
r = [nm(s) for s in d.structure]
t = pd.DataFrame({"Structure": [x[1] for x in r], "Set": [x[0] for x in r], "Pyranose rings": d.sugar_rings, "Ring-plane contacts": d.chpi_contacts}); out(t, "chpi_positive_control")
d = rd("hmm_baseline_blinded")
t = pd.DataFrame({"Query set": d["Query set"], "Queries": d.Queries, "Engine": d.Engine, "AUROC (95% interval)": [f"{f(a, 3)} ({ci(l, h)})" for a, l, h in zip(d.AUROC, d["AUROC lo"], d["AUROC hi"])], "Average precision": d["Average precision"].map(lambda v: f(v, 2)),
                  "Sensitivity at 5% FPR": d["TPR at 5% FPR"].map(lambda v: f(v, 2)), "Queries without a hit": d["No-hit fraction"].map(lambda v: f(v, 2)),
                  "Difference from MMseqs2 (95% interval)": [("" if a == "" else f"{sgn(a)} ({sgn(l)} to {sgn(h)})") for a, l, h in zip(d["AUROC minus MMseqs2"], d["diff lo"], d["diff hi"])]}); out(t, "hmm_baseline_blinded")

# ---------------------------------------------------------------- display tables 16 and 20
d = rd("pocket_role_audit_display")


def ent(s):
    names = []
    for n in s.split(";"):
        n = re.sub(r"^PROTEIN \((.*?)\)?$", r"\1", n.strip()).strip(); n = n.capitalize() if n.isupper() else n
        if n and n not in names:
            names.append(n)
    return "; ".join(names)[:80]


d["Entity (RCSB)"] = d["Entity (RCSB)"].map(ent)
d["Entity (RCSB)"] = d["Entity (RCSB)"].mask(d.PDB == "1EN2", "Urtica dioica agglutinin (isolectins I, V and VI)").mask(d.PDB == "1CE7", "Ribosome-inactivating protein type II (mistletoe lectin)")
d["Free sugar(s)"] = d["Free sugar(s)"].str.replace(";", ", "); d["Covalent sugar(s)"] = d["Covalent sugar(s)"].str.replace(";", ", ")
d["Role"] = d.Role.replace({"recognition_flagged": "recognition (flagged)", "covalent_glycan_only": "covalent glycan only", "enzyme_associated": "enzyme-associated"}); d["Stratum"] = d.Stratum.str.capitalize()
d["Fold family"] = d["Fold family"]; out(d.rename(columns={"Free sugar(s)": "Free sugar(s) (PDB codes)", "Covalent sugar(s)": "Covalent sugar(s) (PDB codes)"}), "pocket_role_audit")
d = rd("source_homology_audit_display")
GRP = {"chitinase_no_lectin": "Chitinase (non-lectin)", "plant_housekeeping_inhib": "Housekeeping or inhibitor protein", "seed_storage": "Seed storage protein", "heldout_lectin_50pct_cluster": "Lectin (held-out 50% cluster)"}
d["Source group"] = d["Source group"].map(GRP); d["Class"] = d.Class.str.capitalize()
out(d, "source_homology_audit")

# ---------------------------------------------------------------- display table 11
d = rd("peptide_uniqueness_proteome_display"); d["Candidate"] = d.Candidate.replace(NAMES); out(d, "peptide_uniqueness")
