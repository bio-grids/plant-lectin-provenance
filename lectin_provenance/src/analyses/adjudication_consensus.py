"""Consensus states after the first curator checked every disputed cell against the papers (12 PDFs and 2 open-access XML files) and applied the rubric definitions.

States: R reported | NF not found after complete review (keyword scan of the whole text and reading of the relevant sections) | NA not assessed. PgL and AML are abstract-level only (no PDF) and keep NA for anything the abstract does not state.
Definitions fixed here: potency = IC50/ED50/CC50 against tumour cells (brine-shrimp LC50 is recorded separately); normal-cell control = non-malignant mammalian cells exposed to the lectin with a viability or cytotoxicity readout
(normal-mouse groups and peritoneal-cell counts in treated mice are 'normal-animal comparison'); EAC in vivo must be a result of that paper (a cited earlier result does not count).
Output: adjudication/adjudication_consensus.csv (no manuscript file is changed by this script).
"""
import pandas as pd

from workflows.lectin_common import ROOT

OUT = ROOT / "lectin_provenance/adjudication"
E = ["eac_in_vitro", "human_cell_lines", "eac_in_vivo", "potency_tumour", "brine_shrimp_lc50", "normal_cell_control", "normal_animal_comparison", "inhibiting_sugars", "sugar_blocks_cancer_endpoint"]
# pmid: (candidate, basis, states in the order of E, P level, grade, evidence note)
rows = [
 # pmid, candidate, basis, vitro, human, vivo, potency, lc50, normcell, normanimal, sugar, sugarblock, P, grade, note
 ("28461165", "KRL2", "PDF", "R", "R", "R", "NF", "NF", "NF", "NF", "R", "NF", "P0", "B", "EAC 43.7% at 160 ug/ml; U87 tested, no effect (counts as tested); in vivo 3 and 6 mg/kg/day; apoptosis"),
 ("31505204", "KRL", "PDF", "NF", "R", "NF", "NF", "NF", "NF", "NF", "NF", "NF", "P3", "B", "colon lines SW480 and SW48 only; EAC and sugars are cited from earlier work, not tested here; apoptosis in two responsive lines"),
 ("33817805", "TDSL", "PDF", "NF", "NF", "R", "NF", "R", "NF", "R", "R", "NF", "P0", "B", "in vivo with normal-mouse group; brine shrimp LC50 84 ug/ml; G0/G1 arrest"),
 ("29037871", "MOSL", "PDF", "R", "NF", "R", "NF", "R", "NF", "NF", "R", "NF", "P1", "B", "EAC MTT; in vivo 2 and 4 mg/kg/day; apoptosis"),
 ("38037833", "PgL", "abstract", "R", "NA", "R", "NA", "NA", "NA", "NA", "R", "NA", "P1", "C", "abstract only: EAC in vitro and in vivo at 1.5 and 3.0 mg/kg/day; two inhibiting sugars are named in the indexed abstract; everything else not stated"),
 ("26733170", "STL", "PDF", "R", "NF", "NF", "NF", "NF", "NF", "NF", "NF", "NF", "P1", "C", "EAC MTT 8-36%; the 79.84% in vivo result is cited from an earlier paper [1], not a result of this one; MCF-7 only discussed"),
 ("25542240", "MCL", "PDF", "R", "NF", "R", "NF", "R", "NF", "R", "R", "NF", "P2", "B", "EAC MTT 8-23%; in vivo 1.2/2.0/2.8; normal mice without EAC in the haematology comparison; sugar abolished non-cancer activity; LC50 49.7"),
 ("38614377", "AML", "abstract", "R", "R", "R", "NA", "NA", "NA", "NA", "R", "NA", "P1", "C", "abstract only: EAC 35% and A549 40% at 512 ug/ml; in vivo 2.5 and 5.0 mg/kg/day; the inhibiting sugar is named in the indexed abstract; controls not stated"),
 ("38893406", "CPL", "XML", "NA", "R", "R", "R", "R", "NF", "R", "R", "NF", "P1", "B", "MCF-7 and A549 MTT with IC50 205.97 and 674.0 ug/ml; in vivo 3 and 6 mg/kg/day; normal-mouse blood parameters; EAC in vitro result not found (EAC wells named in the MTT method)"),
 ("33878355", "AGL", "PDF", "R", "NF", "R", "NF", "R", "NF", "NF", "R", "NF", "P1", "B", "EAC MTT; in vivo 2 and 4 mg/kg/day; apoptosis genes; Caco-2 only discussed"),
 ("30521911", "GDL", "PDF", "R", "R", "NF", "NF", "NF", "NF", "NF", "R", "NF", "P0", "C", "EAC 60% at 160 ug/ml; HeLa not inhibited; no in vivo experiment (mice only as erythrocyte source)"),
 ("38312555", "MZSL", "XML", "R", "R", "NF", "R", "R", "NF", "NF", "NA", "NF", "P0", "C", "EAC 21.64% at 80 ug/ml; MCF-7 and A549 IC50 70.66 and 107.64 ug/ml; no in vivo; sugar inhibition not found in the sections searched"),
 ("21707523", "KRL", "PDF", "NF", "NF", "R", "NF", "R", "NF", "NF", "R", "NF", "P3", "C", "in vivo 1.25 and 2.5 mg/kg/day; no in vitro growth result; N-terminal ADTIVAV; LC50 18"),
 ("21291421", "NNTL", "PDF", "NF", "NF", "R", "NF", "R", "NF", "NF", "R", "NF", "P3", "C", "in vivo 1.5 and 3 mg/kg/day; N-terminal -PEEADYLTE; LC50 120; o-nitrophenyl-galactoside best inhibitor"),
 ("23867650", "PEA", "PDF", "R", "NF", "R", "NF", "NF", "NF", "R", "R", "NF", "P2", "B", "EAC MTT 11.7-84% at 8-120 ug/ml; in vivo 1.4 and 2.8; normal-mouse haematology group; apoptosis, G2/M"),
 ("22185504", "TCSL", "PDF", "NF", "NF", "R", "NF", "R", "NF", "R", "R", "NF", "P2", "C", "in vivo 1 and 2 mg/kg/day; peritoneal-cell counts in normal treated mice = normal-animal comparison, not a normal-cell cytotoxicity control; LC50 261"),
]
cols = ["pmid", "candidate", "text_basis"] + E + ["preparation_level", "evidence_grade", "evidence_note"]
D = pd.DataFrame([[r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9], r[10], r[11], r[12], r[13], r[14]] for r in rows], columns=cols)
D.to_csv(OUT / "adjudication_consensus.csv", index=False)
cnt = {e: dict(D[e].value_counts()) for e in E}
for e in E:
    print(f"{e:28s} R={cnt[e].get('R', 0):2d} NF={cnt[e].get('NF', 0):2d} NA={cnt[e].get('NA', 0):2d}")
print(D.evidence_grade.value_counts().to_dict(), D.preparation_level.value_counts().to_dict())
