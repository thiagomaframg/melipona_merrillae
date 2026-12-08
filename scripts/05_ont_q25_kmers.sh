#!/usr/bin/env bash
# Espectro de k-mers limpo do ONT: só reads >=Q25 (erro baixo), contador sem truncar (-cs 1e6).
set -euo pipefail
P=$HOME/projetos/asf/seminigra; cd $P
source $HOME/bin/anaconda3/etc/profile.d/conda.sh; conda activate ont_trim
Q=02_trim/ont/ONT_clean.q25.l1000.fq.gz
[[ -s $Q ]] || { zcat 02_trim/ont/ONT_clean.q10.l1000.fq.gz | chopper -q 25 -l 1000 --threads 16 | pigz -p 16 > $Q.tmp && mv $Q.tmp $Q; }
conda deactivate
# KMC não lê FASTQ de reads longos (parser falha com reads grandes de ONT) -> FASTA com cabeçalhos curtos
A=02_trim/ont/ONT_clean.q25.l1000.fa.gz
[[ -s $A ]] || { zcat $Q | awk 'NR%4==1{print ">" ++n} NR%4==2{print}' | pigz -p 8 > $A.tmp && mv $A.tmp $A; }
seqkit stats -a -T -j 8 $Q > 05_kmer_ont/q25_stats.tsv
cd 05_kmer_ont; echo $P/$A > q25_files.txt
for K in 21 31; do
  mkdir -p k$K/tmp
  kmc -k$K -m48 -t16 -ci1 -cs1000000 -fm @q25_files.txt k$K/ont k$K/tmp
  kmc_tools transform k$K/ont histogram k$K/ont_k$K.hist -cx1000000
  rm -rf k$K/tmp k$K/ont.kmc_pre k$K/ont.kmc_suf
done
