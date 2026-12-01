#!/bin/sh
# Profile-HMM baseline (HMMER 3.4) inside firesimulations/phylo:1.0-hmmer-r1.
# Reference-only profiles: MAFFT alignment of each atlas fold family -> hmmbuild. Pfam profiles: downloaded separately.
set -e
# Step 0 (md-analysis image): python hmm_baseline_families.py  (writes $H/ref/*.fasta)
cd lectin_provenance
H=data/sequences/hmm_baseline; mkdir -p $H/ref $H/scores
for f in $H/ref/*.fasta; do b=${f%.fasta}; mafft --auto --thread 4 --quiet $f > $b.aln.fa; hmmbuild --amino -n $(basename $b) $b.hmm $b.aln.fa > $b.build.log; done
cat $H/ref/*.hmm > $H/ref_profiles.hmm
if [ ! -s "$H/pfam_profiles.hmm" ]; then
  cat "$H"/pfam/*.hmm > "$H/pfam_profiles.hmm"
fi
for set in ref pfam; do
  for q in blinded fragments; do
    if [ $q = blinded ]; then F=data/sequences/blinded_control_queries.fasta; else F=data/sequences/fragment_study/fragments.fasta; fi
    hmmsearch --max -E 1000000 --noali --cpu 4 --tblout $H/scores/${set}_${q}.tbl -o /dev/null $H/${set}_profiles.hmm $F
  done
done
ls $H/scores
