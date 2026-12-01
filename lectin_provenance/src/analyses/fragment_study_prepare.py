"""Peptide-length sweep for the blinded sequence control: fragments of 8-50 aa from the same 100 sources (3 random positions each)."""
import csv, random
from Bio import SeqIO
from workflows.lectin_common import ROOT
S = ROOT / "lectin_provenance/data/sequences"; D = S / "fragment_study"
labels = {r["query_id"]: r for r in csv.DictReader(open(S / "blinded_control_labels.csv"))}
full = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(S / "blinded_control_queries.fasta", "fasta") if labels[r.id.split()[0]]["mode"] == "full"}
rng = random.Random(2026); rows = []; fa = []
for qid, seq in full.items():
    lab = labels[qid]
    for L in (8, 10, 12, 15, 20, 25, 35, 50):
        for rep in range(3):
            if len(seq) <= L: continue
            st = rng.randrange(0, len(seq) - L + 1); fid = f"FR_{qid}_{L}_{rep}"
            fa.append(f">{fid}\n{seq[st:st+L]}"); rows.append(dict(query_id=fid, source_query=qid, is_lectin=lab["is_lectin"], length=L, rep=rep, source_accession=lab["source_accession"], cluster_50=lab["cluster_50"]))
(D / "fragments.fasta").write_text("\n".join(fa) + "\n")
with open(D / "fragment_labels.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(len(full), "sources;", len(rows), "fragments")
