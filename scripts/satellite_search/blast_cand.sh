#!/bin/bash
cd ~/projetos/asf/seminigra/43_satelites_busca
blastn -task blastn -word_size 11 -query q_cand.fa -db blast/contigsdb -dust no -soft_masking false -evalue 1e-10 -max_target_seqs 100000 -max_hsps 1000000 -num_threads 24 -outfmt "6 qseqid sseqid sstart send pident length qstart qend" -out blast/cand_vs_contigs.tsv.tmp > blast/cand.log 2>&1 && mv blast/cand_vs_contigs.tsv.tmp blast/cand_vs_contigs.tsv && touch blast/cand.done
