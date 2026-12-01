"""Verify primary article counts from the bundled study tables."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median


PACKAGE = Path(__file__).resolve().parent


def records(path: str) -> list[dict[str, str]]:
    with (PACKAGE / path).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main() -> None:
    registry = records("data/literature/bd_lectin_literature_registry.csv")
    assert len(registry) == 46, "Expected 46 indexed records"
    assert sum(not row["exclusion_reason"] for row in registry) == 44, "Expected 44 eligible records"
    ledger = records("evidence_ledger/endpoint_ledger.csv")
    assert len(ledger) == 29 and sum(row["cohort"] == "bd" for row in ledger) == 16, "Endpoint table counts differ"
    print("Literature: 46 indexed records, 44 eligible, 29 endpoint records (16 Bangladeshi preparations).")
    benchmark = records("outputs/article_tables/pocket_benchmark_results.csv")
    assert len(benchmark) == 70, "Expected 70 benchmark pairs"
    values = [float(row["pocket_ca_rmsd_global_sup_A"]) for row in benchmark if row["pocket_ca_rmsd_global_sup_A"]]
    assert len(values) == 50 and round(median(values), 2) == 0.44, "Pocket benchmark differs"
    print("Structure benchmark: 70 pairs, 50 evaluable pockets, median Cα deviation 0.44 Å.")

    endpoints = records("adjudication/adjudication_consensus.csv")
    for endpoint, expected in (("eac_in_vitro", 10), ("eac_in_vivo", 12), ("human_cell_lines", 6),
                               ("inhibiting_sugars", 13), ("normal_cell_control", 0),
                               ("sugar_blocks_cancer_endpoint", 0)):
        assert sum(row[endpoint] == "R" for row in endpoints) == expected, f"Endpoint count differs: {endpoint}"

    scores = records("outputs/article_tables/hmm_baseline_blinded.csv")
    aurocs = {row["Engine"]: float(row["AUROC"]) for row in scores if row["Query set"] == "All 150 blinded queries"}
    for method, expected in (("MMseqs2", 0.789), ("ESM-2", 0.752), ("HMM (reference-built)", 0.887)):
        assert aurocs[method] == expected, f"AUROC differs: {method}"

    peptides = records("outputs/article_tables/peptide_uniqueness_proteome.csv")
    dll = next(row for row in peptides if row["Candidate"] == "DLLII")
    assert (dll["Sequence-unique, both (peptides)"], dll["Tryptic peptides"]) == ("26", "29")

    scenarios = defaultdict(list)
    for row in records("outputs/article_tables/rank_scenario_grid.csv"):
        key = (row["alpha"], row["p_identity_downgrade"], row["p_grade_shift"])
        scenarios[key].append((float(row["top2"]), row["candidate"]))
    assert len(scenarios) == 48
    assert all({name for _, name in sorted(rows, reverse=True)[:2]} == {"TCSL", "MCL"} for rows in scenarios.values())
    print("Verified endpoint counts, headline AUROCs, DLL-II peptide counts and 48 ranking scenarios.")



if __name__ == "__main__":
    main()
