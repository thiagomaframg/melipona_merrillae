#!/bin/bash
# Polimento com Medaka 2.2.2 (CPU) da montagem Raven 40x (31_raven_M_long40x, já com 2 rodadas de racon).
# Reads: subamostra aleatória de 40% das ONT Q25 (≈15 Gb, ≈48x da montagem de 315 Mb). Modelo: reads Dorado sup@v5.0.0 (R10.4.1 e8.2 400 bps).
# Sem -f: se for interrompido (guard), rodar de novo reaproveita o BAM e os blocos já inferidos.
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/33_medaka_raven40; mkdir -p $W && cd $W
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate medaka
if [ ! -s reads_p40.fa.gz ]; then
  echo "$(date) subamostrando reads"; seqkit sample -p 0.4 -s 11 -j 8 $P/02_trim/ont/ONT_clean.q25.l1000.fa.gz | pigz -p 8 -1 > reads_p40.fa.gz.tmp && mv reads_p40.fa.gz.tmp reads_p40.fa.gz
fi
seqkit stats -j 8 reads_p40.fa.gz | tee reads_stats.txt
echo "$(date) iniciando medaka_consensus"
medaka_consensus -i reads_p40.fa.gz -d $P/31_raven_M_long40x/raven.asm.fasta -o out -t 16 -m r1041_e82_400bps_sup_v5.0.0 -b 50
echo "$(date) Medaka terminou"
