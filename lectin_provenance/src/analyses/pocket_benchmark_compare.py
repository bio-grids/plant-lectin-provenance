"""Expanded AlphaFold DB vs crystal carbohydrate-pocket benchmark (original 18 held-out + redundancy-controlled expansion).

Adds side-chain chi1 agreement, ligand-contact recovery and ligand clash counts to the existing Calpha/heavy-atom metrics.
Usage: python -m lectin_provenance.src.analyses.pocket_benchmark_compare
"""
import csv, json, math
import numpy as np, gemmi
from scipy.stats import spearmanr
from lectin_provenance.src.controls.evaluate_af2_control import (
    CARBOHYDRATE_CCDS, _best_chain_and_mapping, _ca_residues, _pocket_and_metal_indices, compare_pair)
from workflows.lectin_common import ROOT, boot_ci

# initial release dates (RCSB data API, retrieved 25 November 2026) of the 18 original-control entries; the AlphaFold2 training cutoff is 2018-04-30
CONTROL_RELEASED = {"1NLS": "1997-11-26", "7V4Z": "2022-03-09", "1B2P": "1999-07-22", "1HEV": "1994-01-31", "3C9Z": "2008-11-25", "5T5L": "2016-12-28", "1OUW": "2003-11-11", "3DZW": "2009-08-11", "1MMC": "1996-03-08",
                    "1M2T": "2003-06-24", "9C4I": "2024-06-26", "5T1X": "2016-09-14", "1EN2": "2000-06-21", "1ABR": "1995-02-07", "4U36": "2014-12-31", "3LLZ": "2010-09-22", "5D5G": "2015-09-02", "2UVO": "2008-05-27"}

STUDY = ROOT / "lectin_provenance"; REG = ROOT / "lectin_provenance/data/downloads/structures"; TAB = STUDY / "outputs/article_tables"


def chi1(res):
    try:
        n, ca, cb = res.find_atom("N", "\0"), res.find_atom("CA", "\0"), res.find_atom("CB", "\0")
        g = next((res.find_atom(x, "\0") for x in ("CG", "OG", "OG1", "SG", "CG1") if res.find_atom(x, "\0")), None)
        if None in (n, ca, cb, g):
            return None
        return math.degrees(gemmi.calculate_dihedral(n.pos, ca.pos, cb.pos, g.pos))
    except Exception:
        return None


def extras(exp_cif, af_cif, pdb):
    exp_st = gemmi.read_structure(str(exp_cif)); af_st = gemmi.read_structure(str(af_cif))
    exp_model = exp_st[0]; af_chain = af_st[0][0]; af_res = _ca_residues(af_chain)
    exp_chain, pairs, _ = _best_chain_and_mapping(exp_model, af_chain)
    exp_res = _ca_residues(exp_chain)
    pocket_idx, _, stratum = _pocket_and_metal_indices(exp_model, exp_res, pdb)
    pos_e = [exp_res[i][3] for i, _ in pairs]; pos_a = [af_res[j][3] for _, j in pairs]
    sup = gemmi.superpose_positions(pos_e, pos_a)
    # ligand atoms near the chain
    chain_cas = [r[3] for r in exp_res]
    lig = [at.pos for ch in exp_model for res in ch if res.name in CARBOHYDRATE_CCDS for at in res if at.element.name != "H"]
    lig = [p for p in lig if any(p.dist(c) <= 10.0 for c in chain_cas)]
    if not lig:
        return dict(chi1_agree_frac=None, contact_recovery=None, ligand_clashes=None, n_contact_res=None)
    # AF atoms in experimental frame
    af_atoms = []
    for j, (_, _, r, _) in enumerate(af_res):
        for at in r:
            if at.element.name != "H":
                af_atoms.append((j, gemmi.Position(sup.transform.apply(at.pos))))
    exp_contact = {i for i, (_, _, r, _) in enumerate(exp_res) if any(at.pos.dist(p) <= 4.0 for at in r if at.element.name != "H" for p in lig)}
    e2a = {ei: aj for ei, aj in pairs}
    af_contact = {j for j, p in af_atoms if any(p.dist(q) <= 4.0 for q in lig)}
    mapped = [ei for ei in exp_contact if ei in e2a]
    rec = (sum(1 for ei in mapped if e2a[ei] in af_contact) / len(mapped)) if mapped else None
    clashes = sum(1 for j, p in af_atoms if any(p.dist(q) < 2.2 for q in lig))
    ok = tot = 0
    for ei in pocket_idx:
        if ei in e2a:
            a, b = chi1(exp_res[ei][2]), chi1(af_res[e2a[ei]][2])
            if a is not None and b is not None:
                tot += 1; d = abs((a - b + 180) % 360 - 180); ok += d <= 30
    return dict(chi1_agree_frac=round(ok / tot, 3) if tot else None, contact_recovery=round(rec, 3) if rec is not None else None,
                ligand_clashes=int(clashes), n_contact_res=len(mapped))


rows = []
man = {r["structure_id"]: r for r in json.load(open(STUDY / "data/structures/structure_assembly_manifest.json"))["records"]}
for r in csv.DictReader(open(STUDY / "outputs/tables/structure_atlas.csv")):
    if r["cohort"] == "L1_candidate" or r["pdb_id"].startswith("HELDOUT") is False and r["cohort"] != "heldout_unilectin":
        pass
    if "HELDOUT" not in r["structure_id"]:
        continue
    m = man[r["structure_id"]]
    exp, af = ROOT / m["cif_cache_path"], ROOT / m["afdb_cache_path"]
    base = compare_pair(exp, af, r["structure_id"]); ex = extras(exp, af, r["structure_id"])
    rows.append(dict(set="original_control", pdb_id=r["pdb_id"], uniprot_accession=r["uniprot_accession"], fold_family=r["fold_family"], post_2018_cutoff=CONTROL_RELEASED[r["pdb_id"]] > "2018-04-30", cluster40_representative="", **base, **ex))
for r in csv.DictReader(open(TAB / "pocket_benchmark_selected.csv")):
    exp, af = REG / f"{r['pdb_id']}-assembly1.cif", REG / f"AF-{r['uniprot_accession']}.cif"
    if not (exp.exists() and af.exists()):
        continue
    try:
        base = compare_pair(exp, af, r["pdb_id"]); ex = extras(exp, af, r["pdb_id"])
    except Exception as e:
        print("skip", r["pdb_id"], e); continue
    rows.append(dict(set="expanded", pdb_id=r["pdb_id"], uniprot_accession=r["uniprot_accession"], fold_family=r["fold_family"], post_2018_cutoff=r["post_2018_cutoff"],
                     cluster40_representative=r["cluster40_representative"], **base, **ex))
cols = list(rows[0].keys())
with open(TAB / "pocket_benchmark_results.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
ev = [r for r in rows if r["pocket_evaluable"] and r["pocket_ca_rmsd_global_sup_A"] is not None]
print("pairs", len(rows), "evaluable", len(ev), "original", sum(r["set"] == "original_control" for r in ev), "expanded", sum(r["set"] == "expanded" for r in ev))
