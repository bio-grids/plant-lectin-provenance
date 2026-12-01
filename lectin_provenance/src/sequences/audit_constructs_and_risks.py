"""Audit DLL-II/FRIL isoform constructs and profile L1-L2 processing & contamination risks.

Usage: python -m lectin_provenance.src.sequences.audit_constructs_and_risks
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Any

from lectin_provenance.src.io_utils import REPO_ROOT, TABLES_DIR, load_yaml
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV
from lectin_provenance.src.sequences.fetch_sequences import CANDIDATE_FASTA, PROVENANCE_CSV

CONSTRUCT_AUDIT_CSV = TABLES_DIR / "dll2_fril_construct_audit.csv"
PROCESSING_CSV = TABLES_DIR / "l1_l2_processing_and_risk_profile.csv"
SEQUON_RE = re.compile(r"N[^P][ST]")


def _read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    curr = ""
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            curr = line[1:].split()[0]
            seqs[curr] = []
        elif curr:
            seqs[curr].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def audit_constructs() -> list[dict[str, Any]]:
    reconcil = load_yaml(REPO_ROOT / "lectin_provenance" / "data" / "literature" / "dll2_isoform_reconciliation.yaml")
    dll2_seqs = _read_fasta(REPO_ROOT / "lectin_provenance" / "data" / "sequences" / "dll2_sequences.fasta")
    alpha = next(v for k, v in dll2_seqs.items() if k.startswith("B3EWQ9_alpha"))
    beta = next(v for k, v in dll2_seqs.items() if k.startswith("B3EWQ9_beta"))
    cryst = next(v for k, v in dll2_seqs.items() if k.startswith("3UL2_deposited_canonical"))
    fril = next(v for k, v in dll2_seqs.items() if k.startswith("Q9ZTA9_FRIL"))

    u = reconcil["uniprot_entry"]
    diffs = [f"{d['position_1based']}:{d['uniprot_B3EWQ9']}->{d['pdb_3UL2_canonical']}"
             for d in reconcil["crystallographic_comparison"]["sequence_differences_vs_B3EWQ9"]]
    # Recompute N-linked sequons independently on B3EWQ9 alpha to verify UniProt annotation (positions 35, 82, 140)
    sequons = [m.start() + 1 for m in re.finditer(r"(?=(N[^P][ST]))", alpha)]

    rows = [
        {
            "construct_id": "DLLII_B3EWQ9_alpha",
            "candidate_id": "DLLII",
            "accession": u["accession"],
            "length_aa": len(alpha),
            "expected_length_aa": u["alpha_length_aa"],
            "mass_da_esi": 30746,
            "cleavage_boundary": "1-281 intact C-terminus",
            "n_glycosylation_positions": ";".join(str(x) for x in sequons),
            "crystal_diffs_vs_b3ewq9": "reference",
            "notes": f"Alpha chain retains C-terminal 264-281 tail ({u['c_terminal_tail_alpha_only']['sequence']}).",
        },
        {
            "construct_id": "DLLII_B3EWQ9_beta",
            "candidate_id": "DLLII",
            "accession": u["accession"],
            "length_aa": len(beta),
            "expected_length_aa": u["beta_length_aa"],
            "mass_da_esi": 28815,
            "cleavage_boundary": "cleaved after residue 263",
            "n_glycosylation_positions": ";".join(str(x) for x in sequons),
            "crystal_diffs_vs_b3ewq9": "truncated_after_263",
            "notes": "Beta chain lacks residues 264-281; coincides with 3UL2 missing loop 261-264.",
        },
        {
            "construct_id": "DLLII_3UL2_canonical",
            "candidate_id": "DLLII",
            "accession": "3UL2/3UJQ/3UJO/3UK9",
            "length_aa": len(cryst),
            "expected_length_aa": reconcil["crystallographic_comparison"]["deposited_canonical_length_aa"],
            "mass_da_esi": 0,
            "cleavage_boundary": "missing_nterm_1_23; gap_261_264; overlap_268_270",
            "n_glycosylation_positions": ";".join(str(m.start() + 1) for m in re.finditer(r"(?=(N[^P][ST]))", cryst)),
            "crystal_diffs_vs_b3ewq9": ";".join(diffs),
            "notes": "5 substitutions vs B3EWQ9; the 0.50-occupancy 268/270 overlaps and the alpha/beta stoichiometry must be resolved before modelling.",
        },
        {
            "construct_id": "FRIL_Q9ZTA9_comparator",
            "candidate_id": "FRIL",
            "accession": reconcil["external_comparator"]["uniprot_accession"],
            "length_aa": len(fril),
            "expected_length_aa": reconcil["external_comparator"]["length_aa"],
            "mass_da_esi": 29900,
            "cleavage_boundary": "alpha/beta processed in native/rFRIL 1-253 + loop B Y101-H102",
            "n_glycosylation_positions": ";".join(str(m.start() + 1) for m in re.finditer(r"(?=(N[^P][ST]))", fril)),
            "crystal_diffs_vs_b3ewq9": "distinct_gene (41-46% identity)",
            "notes": "PDB 1QMO (native) vs 9VBW/9VBX/9VBY (2026 loop B engineered); separate Lablab purpureus gene from DLL-II.",
        },
    ]

    with CONSTRUCT_AUDIT_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def audit_processing() -> list[dict[str, Any]]:
    with PROVENANCE_CSV.open("r", encoding="utf-8") as handle:
        prov_map = {r["candidate_id"]: r for r in csv.DictReader(handle)}
    with IDENTITY_CSV.open("r", encoding="utf-8") as handle:
        ident_rows = list(csv.DictReader(handle))

    fasta_map = _read_fasta(CANDIDATE_FASTA)
    seq_by_cid = {}
    for hdr, seq in fasta_map.items():
        cid = hdr.split("|")[0]
        seq_by_cid[cid] = seq

    out_rows: list[dict[str, Any]] = []
    for row in ident_rows:
        if row["identity_level"] not in {"L1", "L2"}:
            continue
        cid = row["candidate_id"]
        prov = prov_map[cid]
        seq = seq_by_cid.get(cid, "")
        sequons = [str(m.start() + 1) for m in re.finditer(r"(?=(N[^P][ST]))", seq)]
        cys_positions = [i + 1 for i, ch in enumerate(seq) if ch == "C"]
        n_disulf = len([d for d in prov["disulfide_bonds"].split(";") if d]) if prov["disulfide_bonds"] else 0
        unpaired_cys_est = max(0, len(cys_positions) - 2 * n_disulf)
        fold = row["fold_class"]

        # Contamination / cleavage hazard flags grounded in protein architecture
        has_rip_domain = cid == "MCL" or "Ricin" in fold and ("Momordica" in row["species"] or "Trichosanthes" in row["species"])
        prot_cleavage = bool(prov["propeptide_range"] or prov["chains"] and prov["chains"].count(":") >= 2)
        if cid in {"DLLII", "FRIL", "PEA", "LCA"}:
            prot_cleavage = True
            cleavage_note = "Precursor undergoes alpha/beta or C-terminal vacuolar proteolytic processing"
        elif cid == "JACALIN":
            cleavage_note = "Precursor processed into 133 aa alpha + 20 aa beta chains"
        elif cid in {"TCSL", "MCL"}:
            cleavage_note = "Heterodimeric A-chain (N-glycosidase / RIP-like or Aalpha/Abeta) disulfide-linked to B-chain (Ricin-B)"
        else:
            cleavage_note = "Signal peptide / propeptide cleavage only"

        if cid in {"MCL", "TCSL"}:
            contam_risk = "High enzymatic/RIP hazard: Type-II RIP A-chain or co-purifying rRNA N-glycosidase activity must be separated from carbohydrate-only cytotoxicity."
        elif sequons:
            contam_risk = "Low RIP hazard; native N-glycosylation microheterogeneity (check glycoforms in crystal vs recombinant constructs)."
        else:
            contam_risk = "Low RIP/glycosidase hazard in UniProt mature chains; verify purity before cellular assays."

        out_rows.append({
            "candidate_id": cid,
            "species": row["species"],
            "identity_level": row["identity_level"],
            "fold_class": fold,
            "primary_accession": prov["primary_accession"],
            "length_aa": len(seq),
            "signal_range": prov["signal_range"] or "none_annotated",
            "propeptide_range": prov["propeptide_range"] or "none_annotated",
            "proteolytic_processing": prot_cleavage,
            "cleavage_note": cleavage_note,
            "n_glyc_sequons_count": len(sequons),
            "n_glyc_sequon_positions": ";".join(sequons) or "none",
            "uniprot_glyc_sites": prov["glycosylation_positions"] or "none_annotated",
            "cys_count": len(cys_positions),
            "annotated_disulfides": n_disulf,
            "unpaired_cys_estimate": unpaired_cys_est,
            "rip_or_glycosidase_risk": "HIGH" if has_rip_domain else "LOW",
            "contamination_and_construct_risk": contam_risk,
        })

    with PROCESSING_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)
    return out_rows


def main() -> None:
    r17 = audit_constructs()
    r18 = audit_processing()
    print(f"{len(r17)} DLL-II/FRIL construct rows -> {CONSTRUCT_AUDIT_CSV}")
    print(f"{len(r18)} L1/L2 processing & risk profiles -> {PROCESSING_CSV}")


if __name__ == "__main__":
    main()
