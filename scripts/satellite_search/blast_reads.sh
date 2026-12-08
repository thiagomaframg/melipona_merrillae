#!/bin/bash
cd ~/projetos/asf/seminigra/43_satelites_busca
blastn -task blastn -word_size 11 -query McapSat01-2523.fasta -db blast/readsdb -dust no -soft_masking false -evalue 1e-10 -max_target_seqs 1000000 -max_hsps 100000 -num_threads 24 -outfmt "6 qseqid sseqid sstart send pident length qstart qend" -out blast/2523_vs_reads.tsv.tmp > blast/reads.log 2>&1 && mv blast/2523_vs_reads.tsv.tmp blast/2523_vs_reads.tsv && touch blast/reads.done
