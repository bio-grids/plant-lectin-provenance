"""Homologue-filtered sequence-recognition benchmark (md-analysis image): exhaustive Smith-Waterman source-vs-reference alignments, prespecified filtering scenarios,
per-scenario removal lists, filtered family alignments for profile HMMs, shuffled-peptide controls and query lists.

Scenarios (fixed before any filtered score was computed; applied per query source, symmetrically to the 25 lectin and 25 decoy sources; the reference atlas
already withholds each lectin source's 50%-identity MMseqs2 cluster):
  S0  existing reference (no further removal)
  S1  remove reference entries that are identical or near-identical to the source (local identity >= 95% and source coverage >= 90%)
  S2  additionally remove high-identity, high-coverage homologues (identity >= 50% and source coverage >= 70%)
  S3  additionally remove homologous recognition domains (identity >= 30% and source coverage >= 50%)
Local alignments: Biopython PairwiseAligner, local mode, BLOSUM62, gap open 11, extend 1; identity = identical aligned positions / aligned positions; coverage = aligned source residues / source length.

Usage (repo root): python -m lectin_provenance.src.analyses.homologue_filter_prepare
"""
from __future__ import annotations

import csv
import random
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

from workflows.lectin_common import ROOT

S = ROOT / "lectin_provenance/data/sequences"; OUT = S / "homologue_filter"; OUT.mkdir(exist_ok=True)
SC = {"S1": (95, 90), "S2": (50, 70), "S3": (30, 50)}
ref = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(S / "blinded_ref_atlas.fasta", "fasta")}
lab = pd.read_csv(S / "blinded_control_labels.csv"); qs = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(S / "blinded_control_queries.fasta", "fasta")}
full = lab[lab["mode"] == "full"].set_index("source_accession")
al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "local"


def sw(args):
    src, qid = args; a = qs[qid]; out = []
    for rid, b in ref.items():
        x = al.align(a, b)[0]; n = m = q = 0
        for (s1, e1), (s2, e2) in zip(*x.aligned):
            m += e1 - s1; q += e1 - s1; n += sum(1 for k in range(e1 - s1) if a[s1 + k] == b[s2 + k])
        out.append((src, rid, round(float(x.score), 1), round(100 * n / max(m, 1), 1), round(100 * q / len(a), 1)))
    return out


if __name__ == "__main__":
    srcs = [(acc, r.query_id) for acc, r in full.iterrows()]
    with ProcessPoolExecutor(10) as ex:
        rows = [r for part in ex.map(sw, srcs) for r in part]
    M = pd.DataFrame(rows, columns=["source_accession", "ref_id", "sw_score", "ident_pct", "src_cov_pct"]); M.to_csv(OUT / "source_vs_reference_sw.csv", index=False)
    rem = []
    for sc, (ti, tc) in SC.items():
        sel = M[(M.ident_pct >= ti) & (M.src_cov_pct >= tc)]
        rem.append(sel.assign(scenario=sc)[["scenario", "source_accession", "ref_id", "ident_pct", "src_cov_pct"]])
    R = pd.concat(rem); R.to_csv(OUT / "removal_lists.csv", index=False)
    summ = R.groupby("scenario").agg(pairs=("ref_id", "size"), sources_affected=("source_accession", "nunique"), refs_removed_total=("ref_id", "nunique")).reset_index()
    print(summ.to_string())
    best = M.sort_values("ident_pct", ascending=False).groupby("source_accession").first().reset_index().merge(full.reset_index()[["source_accession", "is_lectin", "source_group"]], on="source_accession")
    best.to_csv(OUT / "best_hit_per_source.csv", index=False)
    print(best.groupby("is_lectin").ident_pct.describe())
    # shuffled controls: each fragment's residues permuted (composition preserved), seed fixed
    fl = pd.read_csv(S / "fragment_study/fragment_labels.csv"); fr = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(S / "fragment_study/fragments.fasta", "fasta")}
    rnd = random.Random(2026); sh = {}
    for k, v in fr.items():
        l = list(v); rnd.shuffle(l); sh["SHUF_" + k] = "".join(l)
    (OUT / "fragments_shuffled.fasta").write_text("".join(f">{k}\n{v}\n" for k, v in sh.items()))
    print(len(fr), "fragments,", len(sh), "shuffled")
