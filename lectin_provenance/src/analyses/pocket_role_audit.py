"""Functional audit of the 50 evaluable AlphaFold DB pocket comparisons, and cluster-aware re-analysis.

For every evaluable pocket: PDB title and entity description (RCSB, public), carbohydrate components in the deposited assembly, whether each instance is covalently attached to the polymer
(geometric: <= 2.0 A to ASN ND2 / SER OG / THR OG1), a rule-based ligand role (rules below), a primary/secondary stratum, and the sequence-identity cluster (greedy by resolution as in the expansion-set selection, >= 40% identity over the shorter sequence; original-control entries join the nearest expansion cluster or form their own).
Roles are inferred from deposited metadata. Ambiguous roles are identified in the output.

Role rules (applied in order):
  1. no free (non-covalent) carbohydrate instance               -> covalent_glycan_only  (secondary)
  2. description/title names a type I ribosome-inactivating protein, an enzyme or inhibitor -> enzyme_associated (secondary)
  3. fold family Chitinase-like, Ricin-B or LysM-like with a free sugar -> recognition_flagged (primary, ambiguous ligand role)
  4. otherwise                                                    -> recognition (primary)
Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.pocket_role_audit
"""
from __future__ import annotations

import json
import re

import gemmi
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

from lectin_provenance.src.controls.evaluate_af2_control import CARBOHYDRATE_CCDS
from workflows.lectin_common import ROOT, boot_ci, dump_numbers, paths, save_table

STUDY = ROOT / "lectin_provenance"; FIG, TAB = paths("lectin_provenance")
REG = ROOT / "lectin_provenance/data/downloads"; META = json.load(open(REG / "structures/rcsb_entity_descriptions.json"))
d = pd.read_csv(TAB / "pocket_benchmark_results.csv"); sel = pd.read_csv(TAB / "pocket_benchmark_selected.csv")
atlas = pd.read_csv(STUDY / "outputs/tables/unilectin3d_plant_atlas.csv").set_index("uniprot_accession")
e = d[d.pocket_evaluable & d.pocket_ca_rmsd_global_sup_A.notna()].copy(); e["rmsd"] = e.pocket_ca_rmsd_global_sup_A
seqs = {rec.id.split("|")[0]: str(rec.seq) for rec in SeqIO.parse(STUDY / "data/sequences/unilectin3d_plant_atlas.fasta", "fasta")}
ENZ = re.compile(r"oxidoreductase|ribosome[- ]inactivating|\brip\b|chitinase(?!.*lectin)|amylase|invertase|fructofuranosidase|glucosidase|galactosidase|inhibitor|peroxidase|xylanase|lipase|protease|nuclease", re.I)
FLAG = {"Chitinase-like", "Ricin-B", "LysM-like"}


def find_cif(pdb):
    for p in REG.glob(f"*/{pdb}-assembly1.cif"):
        return p
    for p in REG.glob(f"*/{pdb}.cif"):
        return p


def carb_instances(pdb, chain):
    st = gemmi.read_structure(str(find_cif(pdb))); st.setup_entities(); model = st[0]; ns = gemmi.NeighborSearch(model, st.cell, 5).populate(); out = []
    for ch in model:
        for r in ch:
            if r.name in CARBOHYDRATE_CCDS and r.het_flag == "H":
                cov = False
                for a in r:
                    for m in ns.find_atoms(a.pos, "\0", radius=2.0):
                        c = m.to_cra(model)
                        if c.chain.name == chain and c.residue.entity_type == gemmi.EntityType.Polymer and c.residue.name in ("ASN", "SER", "THR") and c.atom.name in ("ND2", "OG", "OG1"):   # attachment to the benchmarked lectin chain only; a glycosylated peptide ligand is the antigen, not a covalent glycan of the lectin
                            cov = True
                out.append((r.name, cov))
    return out


rows = []
for r in e.itertuples():
    pdb = r.pdb_id; inst = carb_instances(pdb, r.exp_chain_matched); free = [n for n, c in inst if not c]; cov = [n for n, c in inst if c]
    m = META.get(pdb, {}); title = (m.get("struct") or {}).get("title", ""); desc = "; ".join(p["rcsb_polymer_entity"]["pdbx_description"] for p in m.get("polymer_entities", []))
    name = atlas.loc[r.uniprot_accession, "protein_name"] if r.uniprot_accession in atlas.index else ""
    text = f"{title} {desc} {name}"
    if not free:
        role, stratum, why = "covalent_glycan_only", "secondary", "only covalently attached carbohydrate instances"
    elif ENZ.search(text):
        role, stratum, why = "enzyme_associated", "secondary", "enzyme, inhibitor or type I ribosome-inactivating protein"
    elif r.fold_family in FLAG:
        role, stratum, why = "recognition_flagged", "primary", f"{r.fold_family}: ligand role is ambiguous in deposited metadata"
    else:
        role, stratum, why = "recognition", "primary", "free carbohydrate in a lectin of a recognition fold"
    rows.append(dict(pdb_id=pdb, set=r.set, uniprot=r.uniprot_accession, fold_family=r.fold_family, title=title[:90], entity=desc[:70], free_carbohydrates=";".join(sorted(set(free))), n_free=len(free), covalent_carbohydrates=";".join(sorted(set(cov))), n_covalent=len(cov),
                     role=role, stratum=stratum, reason=why, pocket_ca_rmsd_A=round(r.rmsd, 2), pocket_plddt=r.mean_pocket_plddt, mapping_pct=r.mapping_coverage_pct))
A = pd.DataFrame(rows); save_table(A, TAB, "pocket_role_audit")

# ---------------------------------------------------------------- identity clusters (single linkage, >= 40% over the shorter sequence)
al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"


def ident(a, b):
    x = al.align(a, b)[0]; n = sum(1 for (s1, e1), (s2, e2) in zip(*x.aligned) for k in range(e1 - s1) if a[s1 + k] == b[s2 + k]); return 100 * n / min(len(a), len(b))


reps = list(sel[sel.cluster40_representative == True].uniprot_accession); exp_cl = dict(zip(sel.uniprot_accession, sel.cluster40)); cl = {}; orig_reps = []
for acc in A.uniprot:
    if acc in exp_cl:
        cl[acc] = f"E{exp_cl[acc]}"; continue
    hit = next((rp for rp in reps if acc in seqs and rp in seqs and ident(seqs[acc], seqs[rp]) >= 40), None)
    if hit is not None:
        cl[acc] = f"E{exp_cl[hit]}"; continue
    hit = next((rp for rp in orig_reps if acc in seqs and rp in seqs and ident(seqs[acc], seqs[rp]) >= 40), None)
    if hit is None:
        orig_reps.append(acc); cl[acc] = f"O{len(orig_reps)}"
    else:
        cl[acc] = cl[hit]
find = lambda a: cl[a]
A["cluster40_all50"] = A.uniprot.map(find); A["n_accessions_per_pdb_cluster"] = A.groupby("cluster40_all50").pdb_id.transform("count")
save_table(A, TAB, "pocket_role_audit")

# ---------------------------------------------------------------- re-analysis by stratum with cluster-blocked intervals
rng = np.random.default_rng(2026)


def cluster_boot(x, stat, n=4000):
    cl = x.cluster40_all50.values; groups = np.unique(cl); idx = {g: np.where(cl == g)[0] for g in groups}; v = x.pocket_ca_rmsd_A.values; out = []
    for _ in range(n):
        pick = rng.choice(groups, len(groups)); out.append(stat(v[np.concatenate([idx[g] for g in pick])]))
    return round(float(np.percentile(out, 2.5)), 2), round(float(np.percentile(out, 97.5)), 2)


def row(x, label):
    med = float(np.median(x.pocket_ca_rmsd_A)); lo, hi = cluster_boot(x, np.median); flo, fhi = cluster_boot(x, lambda v: float((v <= 1.5).mean()))
    return {"Subset": label, "n pockets": len(x), "Clusters (≥ 40% identity)": x.cluster40_all50.nunique(), "Median pocket Cα RMSD (Å)": round(med, 2), "Cluster-blocked 95% CI": f"{lo:.2f}–{hi:.2f}",
            "Within 1.5 Å (%)": round(100 * (x.pocket_ca_rmsd_A <= 1.5).mean(), 1), "Within 1.5 Å, cluster-blocked 95% CI (%)": f"{100 * flo:.1f}–{100 * fhi:.1f}"}


one = A.sort_values("pocket_ca_rmsd_A").drop_duplicates("uniprot")        # one pocket per accession (the lowest RMSD would bias; use the first listed instead)
one = A.drop_duplicates("uniprot")
subsets = [row(A, "All evaluable pockets"), row(A[A.stratum == "primary"], "Primary: free sugar in a recognition lectin"), row(A[A.role == "recognition"], "Recognition, no flag"),
           row(A[A.role == "recognition_flagged"], "Recognition, ambiguous ligand role"), row(A[A.stratum == "secondary"], "Secondary: covalent glycan or enzyme-associated"), row(one, "One pocket per UniProt accession"),
           row(A[(A.stratum == "primary") & (A.pocket_plddt >= 90) & (A.mapping_pct >= 90)], "Primary, pocket pLDDT ≥ 90 and mapping ≥ 90%")]
S = pd.DataFrame(subsets); save_table(S, TAB, "pocket_role_summary")
dump_numbers(dict(n=int(len(A)), roles=A.role.value_counts().to_dict(), n_clusters=int(A.cluster40_all50.nunique()), secondary=A[A.stratum == "secondary"][["pdb_id", "role", "pocket_ca_rmsd_A"]].to_dict("records"),
                  flagged=A[A.role == "recognition_flagged"][["pdb_id", "fold_family", "pocket_ca_rmsd_A"]].to_dict("records")), TAB, "pocket_role_numbers")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(A[["pdb_id", "set", "fold_family", "entity", "free_carbohydrates", "covalent_carbohydrates", "role", "pocket_ca_rmsd_A", "cluster40_all50"]].to_string()); print(S.to_string())

disp = A[["pdb_id", "fold_family", "entity", "free_carbohydrates", "covalent_carbohydrates", "role", "stratum", "pocket_ca_rmsd_A", "pocket_plddt", "mapping_pct"]].copy()
disp.columns = ["PDB", "Fold family", "Entity (RCSB)", "Free sugar(s)", "Covalent sugar(s)", "Role", "Stratum", "Pocket Cα RMSD (Å)", "Pocket pLDDT", "Chain mapped (%)"]
save_table(disp.sort_values(["Stratum", "Role", "PDB"]), TAB, "pocket_role_audit_display")
