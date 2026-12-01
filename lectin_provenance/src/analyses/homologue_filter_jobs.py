"""Homologue-filtered benchmark (md-analysis image): per scenario and affected source, filtered family alignments and query files for hmmbuild/hmmsearch."""
from __future__ import annotations

import pandas as pd
from Bio import SeqIO

from workflows.lectin_common import ROOT

S = ROOT / "lectin_provenance/data/sequences"; V = S / "homologue_filter"; H = S / "hmm_baseline/ref"
R = pd.read_csv(V / "removal_lists.csv"); lab = pd.read_csv(S / "blinded_control_labels.csv"); fl = pd.read_csv(S / "fragment_study/fragment_labels.csv")
bq = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(S / "blinded_control_queries.fasta", "fasta")}
fq = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(S / "fragment_study/fragments.fasta", "fasta")}; sq = {r.id.split()[0]: str(r.seq) for r in SeqIO.parse(V / "fragments_shuffled.fasta", "fasta")}
fams = {p.name.replace(".aln.fa", ""): list(SeqIO.parse(p, "fasta")) for p in sorted(H.glob("*.aln.fa"))}
jobs = []
for sc in ("S2", "S3"):
    for src, g in R[R.scenario.isin(["S1", "S2", "S3"][: ["S1", "S2", "S3"].index(sc) + 1])].groupby("source_accession"):
        rm = set(g.ref_id); d = V / "jobs" / sc / src; d.mkdir(parents=True, exist_ok=True); kept = 0
        for fam, recs in fams.items():
            keep = [r for r in recs if r.id not in rm]; kept += len(keep)
            if len(keep) >= 2:
                SeqIO.write(keep, d / f"{fam}.aln.fa", "fasta")
        qids = list(lab[lab.source_accession == src].query_id); fids = list(fl[fl.source_accession == src].query_id)
        with open(d / "q.fasta", "w") as f:
            for q in qids: f.write(f">{q}\n{bq[q]}\n")
            for q in fids: f.write(f">{q}\n{fq[q]}\n")
            for q in fids: f.write(f">SHUF_{q}\n{sq['SHUF_' + q]}\n")
        jobs.append(dict(scenario=sc, source_accession=src, removed=len(rm), kept_in_family_alignments=kept))
pd.DataFrame(jobs).to_csv(V / "jobs_manifest.csv", index=False); print(len(jobs), "job directories")
