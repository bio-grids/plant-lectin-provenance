"""Peptide uniqueness (in-silico trypsin digest) and a CH-pi geometry positive control over the pocket benchmark.
Usage: python -m lectin_provenance.src.analyses.peptide_and_chpi
"""
import re, csv, itertools, numpy as np, pandas as pd, gemmi
from Bio import SeqIO
from workflows.lectin_common import ROOT, paths, save_table, dump_numbers

STUDY = ROOT / "lectin_provenance"; FIG, TAB = paths("lectin_provenance"); REG = ROOT / "lectin_provenance/data/downloads"
# ---------------- peptide uniqueness
ref = {}
for f in ("unilectin3d_plant_atlas.fasta", "candidate_lectins.fasta"):
    for r in SeqIO.parse(STUDY / "data/sequences" / f, "fasta"):
        ref[r.id.split("|")[0] if f.startswith("unilectin") else r.id.split("|")[1]] = str(r.seq)
cand = {r.id.split("|")[0]: (r.id.split("|")[1], str(r.seq)) for r in SeqIO.parse(STUDY / "data/sequences/candidate_lectins.fasta", "fasta")}
def tryptic(seq, missed=1, lo=6, hi=30):
    cuts = [0] + [m.end() for m in re.finditer(r"[KR](?!P)", seq)] + [len(seq)]
    cuts = sorted(set(cuts)); out = set()
    for i in range(len(cuts) - 1):
        for j in range(i + 1, min(i + 2 + missed, len(cuts))):
            p = seq[cuts[i]:cuts[j]]
            if lo <= len(p) <= hi:
                out.add(p)
    return out
norm = lambda p: p.replace("I", "L")
others = {a: {norm(p) for p in tryptic(s)} for a, s in ref.items()}
rows = []
for cid, (acc, seq) in cand.items():
    mine = {norm(p) for p in tryptic(seq)}
    other_union = set().union(*[v for a, v in others.items() if a != acc and ref[a] != seq])
    uniq = mine - other_union
    cov = np.zeros(len(seq), bool)
    for p in tryptic(seq):
        if norm(p) in uniq:
            for m in re.finditer(re.escape(p), seq):
                cov[m.start():m.end()] = True
    rows.append({"Candidate": cid, "Accession": acc, "Length (aa)": len(seq), "Tryptic peptides (6–30 aa, ≤1 missed cleavage)": len(mine),
                 "Peptides absent from all other entries": len(uniq), "Fraction unique": round(len(uniq) / max(len(mine), 1), 2),
                 "Sequence covered by unique peptides (%)": round(100 * cov.mean(), 1)})
pu = pd.DataFrame(rows); save_table(pu, TAB, "peptide_uniqueness")
# pairwise discrimination for the two ricin-B and the two Lablab lectins
def shared(a, b):
    A = {norm(p) for p in tryptic(cand[a][1])}; B = {norm(p) for p in tryptic(cand[b][1])}
    return len(A & B), len(A), len(B)
NUM = {"pairs": {f"{a}-{b}": shared(a, b) for a, b in [("TCSL", "MCL"), ("DLLII", "FRIL"), ("PEA", "LCA"), ("DLLII", "SBA")] if a in cand and b in cand}}
# ---------------- CH-pi positive control
from lectin_provenance.src.analyses.ring_screen import AROM, RING, SUG, count_chpi, plane  # noqa: F401
res = []
man = pd.read_json(STUDY / "data/structures/structure_assembly_manifest.json")["records"].tolist()
for r in man:
    f = ROOT / r["cif_cache_path"]
    if f.exists():
        ns, nc = count_chpi(f); res.append((r["structure_id"], "original", ns, nc))
sel = pd.read_csv(TAB / "pocket_benchmark_selected.csv")
for r in sel.itertuples():
    f = REG / "structures" / f"{r.pdb_id}-assembly1.cif"
    if f.exists():
        ns, nc = count_chpi(f); res.append((r.pdb_id, "expanded", ns, nc))
cp = pd.DataFrame(res, columns=["structure", "set", "sugar_rings", "chpi_contacts"]).drop_duplicates("structure")     # 2D04 is listed under two accessions (curculin-1 and -2)
w = cp[cp.sugar_rings > 0]
NUM["chpi"] = dict(n_complexes_with_ring=int(len(w)), n_with_contact=int((w.chpi_contacts > 0).sum()), frac=float((w.chpi_contacts > 0).mean()),
                   by_set=w.groupby("set").apply(lambda g: float((g.chpi_contacts > 0).mean())).to_dict(),
                   l1_nine=w[w.structure.isin(["DLLII_3UJQ", "FRIL_1QMO", "TCSL_4HR6", "MCL_4ZLB", "JACALIN_1M26", "PEA_2BQP", "PNA_1CR7", "SBA_1SBD", "LCA_1LEM"])].set_index("structure").chpi_contacts.to_dict())
save_table(cp, TAB, "chpi_positive_control")
dump_numbers(NUM, TAB, "peptide_chpi_numbers"); print(pu.to_string()); print(NUM)
