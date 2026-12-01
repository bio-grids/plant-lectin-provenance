"""Select an expanded, redundancy-controlled set of plant-lectin carbohydrate complexes (no model outputs are used).

Rules fixed before any comparison is run:
  * accession must be in the 745-entry plant atlas and not among the 45 structures of the original control;
  * PDB entry must contain a free carbohydrate ligand from the carbohydrate CCD whitelist; resolution <= 3.0 A;
  * best-resolution entry per accession; greedy selection by resolution with < 40% global identity to any selected sequence.
Usage: python -m lectin_provenance.src.analyses.pocket_benchmark_select
"""
import csv, json
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from lectin_provenance.src.controls.evaluate_af2_control import CARBOHYDRATE_CCDS
from workflows.lectin_common import ROOT

STUDY = ROOT / "lectin_provenance"; REG = ROOT / "lectin_provenance/data/downloads/structures"
meta = json.load(open(REG / "rcsb_metadata.json"))
atlas = {r["uniprot_accession"]: r for r in csv.DictReader(open(STUDY / "outputs/tables/unilectin3d_plant_atlas.csv"))}
seqs = {rec.id.split("|")[0]: str(rec.seq) for rec in SeqIO.parse(STUDY / "data/sequences/unilectin3d_plant_atlas.fasta", "fasta")}
used = list(csv.DictReader(open(STUDY / "outputs/tables/structure_atlas.csv")))
used_acc = {r["uniprot_accession"] for r in used}; used_pdb = {r["pdb_id"] for r in used}
cands = []
for acc, r in atlas.items():
    if acc in used_acc or acc not in seqs:
        continue
    best = None
    for pdb in {i.strip().upper() for i in r["pdb_ids"].replace(",", ";").split(";") if i.strip()}:
        m = meta.get(pdb)
        if not m or pdb in used_pdb or m["resolution"] is None or m["resolution"] > 3.0:
            continue
        carb = sorted(set(m["ligands"]) & CARBOHYDRATE_CCDS)
        if carb and (best is None or m["resolution"] < best[1]["resolution"]):
            best = (pdb, m, carb)
    if best:
        cands.append((best[1]["resolution"], acc, best))
cands.sort()
al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"
def ident(a, b):
    x = al.align(a, b)[0]; n = 0
    for (s1, e1), (s2, e2) in zip(*x.aligned):
        n += sum(1 for k in range(e1 - s1) if a[s1 + k] == b[s2 + k])
    return 100 * n / min(len(a), len(b))
def greedy(th):
    reps = []; assign = {}
    for res, acc, _ in cands:
        for k, rep in enumerate(reps):
            if ident(seqs[acc], seqs[rep]) >= th:
                assign[acc] = k; break
        else:
            reps.append(acc); assign[acc] = len(reps) - 1
    return reps, assign
reps40, a40 = greedy(40); reps70, a70 = greedy(70)
sel = []
for res, acc, (pdb, m, carb) in cands:
    sel.append({"uniprot_accession": acc, "pdb_id": pdb, "fold_family": atlas[acc]["fold_family"], "species": atlas[acc]["species"],
                "protein_name": atlas[acc]["protein_name"], "resolution_A": res, "released": m["released"][:10],
                "post_2018_cutoff": m["released"][:10] > "2018-04-30", "carbohydrate_ligands": ";".join(carb), "length_aa": atlas[acc]["length_aa"],
                "cluster40": a40[acc], "cluster40_representative": acc in reps40, "cluster70": a70[acc], "cluster70_representative": acc in reps70})
out = STUDY / "outputs/article_tables/pocket_benchmark_selected.csv"
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(sel[0].keys())); w.writeheader(); w.writerows(sel)
import collections
print("candidates", len(cands), "clusters40", len(reps40), "clusters70", len(reps70), collections.Counter(s["fold_family"] for s in sel), "post-2018", sum(s["post_2018_cutoff"] for s in sel))
