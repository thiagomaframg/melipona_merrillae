#!/bin/bash
# familias das rodadas 1-5 vs genoma com satelites em N, e vs consensos MmerSat
set -euo pipefail
W=~/projetos/asf/seminigra/44_repeats_anotacao; cd $W/triagem
makeblastdb -in $W/pass1_v0/Mmer.fasta.masked -dbtype nucl -out maskdb > makeblastdb.log
F="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen"
blastn -task blastn -query consensi_r1-5.fa -subject $W/lib/MmerSats_v0.fa -evalue 1e-5 -outfmt "$F" > fam_vs_sats.tsv
blastn -task blastn -db maskdb -query consensi_r1-5.fa -evalue 1e-10 -perc_identity 65 -max_target_seqs 100000 -num_threads 8 -mt_mode 1 -outfmt "$F" > fam_vs_genome.tsv
echo "$(date) ok" > blast.done
