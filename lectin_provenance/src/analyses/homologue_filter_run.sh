#!/bin/sh
# Homologue-filtered benchmark: MMseqs2 once on the full reference (hits filtered afterwards per scenario) and per-source profile builds/searches.
# Run in firesimulations/phylo:1.0-hmmer-r1 from the repository root.
set -e
cd lectin_provenance/data/sequences; V=homologue_filter; mkdir -p $V/mmseqs $V/hmm
for q in blinded:blinded_control_queries.fasta fragments:fragment_study/fragments.fasta shuffled:$V/fragments_shuffled.fasta; do
  n=${q%%:*}; f=${q#*:}
  [ -s $V/mmseqs/$n.tsv ] || mmseqs easy-search $f blinded_ref_atlas.fasta $V/mmseqs/$n.tsv /tmp/mm_$n -s 8 -e 100000 -k 5 --min-length 5 --max-seqs 1000 --format-output "query,target,pident,alnlen,qcov,tcov,evalue,bits" --threads 8 > /dev/null 2>&1
done
for d in $V/jobs/*/*; do
  sc=$(basename $(dirname $d)); src=$(basename $d); out=$V/hmm/${sc}_${src}.tbl
  [ -s $out ] && continue
  for a in $d/*.aln.fa; do hmmbuild --amino -n $(basename $a .aln.fa) ${a%.aln.fa}.hmm $a > /dev/null; done
  cat $d/*.hmm > $d/profiles.hmm
  hmmsearch --max -E 1000000 --noali --cpu 4 --tblout $out -o /dev/null $d/profiles.hmm $d/q.fasta
done
echo done
