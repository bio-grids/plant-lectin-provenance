"""Split the blinded reference atlas into per-family FASTA files (run in md-analysis; no Python in phylo image)."""
import csv, collections
meta = {r["seq_id"]: r["fold_family"] for r in csv.DictReader(open("data/sequences/blinded_ref_atlas.csv"))}
seqs = {}; k = None
for l in open("data/sequences/blinded_ref_atlas.fasta"):
    if l[0] == ">": k = l[1:].split()[0]; seqs[k] = []
    else: seqs[k].append(l.strip())
fam = collections.defaultdict(list)
for k, v in seqs.items(): fam[meta[k]].append((k, "".join(v)))
for f, items in fam.items():
    n = f.replace("/", "_").replace(" ", "_")
    open(f"data/sequences/hmm_baseline/ref/{n}.fasta", "w").write("".join(f">{k}\n{s}\n" for k, s in items))
