"""Homologue-filtered benchmark (md-analysis image): per-query x per-reference score matrices for the alignment-free and exhaustive baselines.

Matrices (queries x 720 reference entries): Smith-Waterman raw score (local, BLOSUM62, 11/1, exhaustive), exact-substring indicator, amino-acid-composition cosine, and ESM-2 cosine
(blinded queries and fragments only; no embeddings exist for the shuffled peptides). Scenario filtering is applied later by masking reference entries per query source.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

from workflows.lectin_common import ROOT

S = ROOT / "lectin_provenance/data/sequences"; V = S / "homologue_filter"
ref = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(S / "blinded_ref_atlas.fasta", "fasta")}; rids = list(ref); rseq = [ref[k] for k in rids]
Q = {}
for p in (S / "blinded_control_queries.fasta", S / "fragment_study/fragments.fasta", V / "fragments_shuffled.fasta"):
    Q.update({r.id.split()[0]: str(r.seq) for r in SeqIO.parse(p, "fasta")})
qids = list(Q); AA = "ACDEFGHIKLMNPQRSTVWY"
al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "local"


def comp(s):
    v = np.array([s.count(a) for a in AA], float); return v / max(v.sum(), 1)


def row(qid):
    q = Q[qid]; sw = np.array([al.score(q, r) for r in rseq], np.float32); ex = np.array([q in r for r in rseq], np.int8); return sw, ex


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as ex:
        res = list(ex.map(row, qids, chunksize=20))
    SW = np.vstack([r[0] for r in res]); EX = np.vstack([r[1] for r in res])
    C = np.vstack([comp(Q[q]) for q in qids]); Rc = np.vstack([comp(s) for s in rseq]); n = lambda a: a / np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1e-9); CO = (n(C) @ n(Rc).T).astype(np.float32)
    # ESM-2 cosine for blinded queries and fragments
    e1 = np.load(S / "esm2_embeddings.npz", allow_pickle=False); e2 = np.load(S / "fragment_study/esm2_fragments.npz", allow_pickle=False)
    i1 = {str(s): i for i, s in enumerate(e1["seq_ids"])}; i2 = {str(s): i for i, s in enumerate(e2["seq_ids"])}
    ES = np.full((len(qids), len(rids)), np.nan, np.float32); R = np.vstack([e1["embeddings"][i1[r]] for r in rids])
    for k, q in enumerate(qids):
        v = e1["embeddings"][i1[q]] if q in i1 else (e2["embeddings"][i2[q]] if q in i2 else None)
        if v is not None:
            ES[k] = R @ v
    np.savez_compressed(V / "score_matrices.npz", qids=np.array(qids), rids=np.array(rids), sw=SW, exact=EX, comp=CO, esm=ES)
    print(SW.shape, int(EX.sum()), float(np.nanmax(ES)))
