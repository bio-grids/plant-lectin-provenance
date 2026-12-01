"""Table 2 (endpoint completeness) from the consensus states for the 16 Bangladeshi preparation papers and the registry record for the 13 independent-group papers (not rechecked)."""
import pandas as pd

from workflows.lectin_common import ROOT, paths, save_table

STUDY = ROOT / "lectin_provenance"; FIG, TAB = paths("lectin_provenance")
ROWS = [("In vitro EAC", "eac_in_vitro"), ("In vivo EAC", "eac_in_vivo"), ("Human cell line", "human_cell_lines"), ("Potency against tumour cells (IC50, ED50 or CC50)", "potency_tumour"), ("Brine-shrimp LC50", "brine_shrimp_lc50"),
        ("Normal-cell control verified", "normal_cell_control"), ("Normal-animal comparison", "normal_animal_comparison"), ("Independent cohort", None), ("Agglutination-inhibiting sugar named", "inhibiting_sugars"), ("Sugar blocks cancer endpoint", "sugar_blocks_cancer_endpoint")]


def build():
    C = pd.read_csv(STUDY / "adjudication/adjudication_consensus.csv", dtype=str, keep_default_na=False); S = pd.read_csv(STUDY / "outputs/tables/independent_group_endpoints.csv"); S = S[S.cohort == "other"]
    ind = {"In vitro EAC": S.eac_in_vitro.astype(str) == "True", "In vivo EAC": S.eac_in_vivo.astype(str) == "True", "Human cell line": S.human_cell_lines.notna(), "Potency against tumour cells (IC50, ED50 or CC50)": S.potency_ic50_lc50.notna(),
           "Normal-cell control verified": S.normal_cell_control.astype(str) == "verified", "Independent cohort": S.independent_cohort.astype(str) == "True", "Agglutination-inhibiting sugar named": S.agglutination_inhibition_sugars.notna(),
           "Sugar blocks cancer endpoint": S.sugar_blocking_of_cancer_endpoint.astype(str) == "True"}
    out = []
    for lab, col in ROWS:
        if col is None:
            b, na = "0/16", 0
        else:
            b, na = f"{int((C[col] == 'R').sum())}/16", int((C[col] == "NA").sum())
        out.append({"Endpoint": lab, "Bangladeshi preparation papers (n=16), reported": b, "Not assessed (of 16)": na, "Independent-group papers (n=13), registry record": f"{int(ind[lab].sum())}/13" if lab in ind else "not recorded"})
    T = pd.DataFrame(out); save_table(T, TAB, "endpoint_completeness"); return T


if __name__ == "__main__":
    print(build().to_string())
