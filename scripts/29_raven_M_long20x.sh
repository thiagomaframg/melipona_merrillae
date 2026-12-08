#!/bin/bash
# Raven 1.8.3 com micromizers (-M) sobre as reads ONT Q25 mais longas até ~20x (16,7 Gb p/ 833 Mb).
# 1ª tentativa (28_raven, todas as reads, 38 Gb) foi encerrada pelo guard: RSS 35 GB e subindo, MemAvailable 7 GB.
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/29_raven_M_long20x
mkdir -p $W && cd $W
IN=$P/02_trim/ont/ONT_clean.q25.l1000.fa.gz
ALVO=16700000000
# limiar de comprimento que acumula ALVO bases, das mais longas para as mais curtas
seqkit fx2tab -n -l -j 8 $IN | awk -F'\t' '{print $2}' | sort -rn --parallel=8 -S 4G | \
  awk -v a=$ALVO '!d{s+=$1; if(s>=a){print $1; d=1}}' > min_len.txt
MINLEN=$(cat min_len.txt); echo "$(date) comprimento mínimo = $MINLEN"
seqkit seq -j 8 -m $MINLEN $IN | pigz -p 8 -1 > ONT_q25_long20x.fa.gz
seqkit stats -j 8 ONT_q25_long20x.fa.gz | tee reads_stats.txt
echo "$(date) iniciando Raven"
raven -t 24 -M -p 2 -F raven.gfa ONT_q25_long20x.fa.gz > raven.asm.fasta 2> raven.log
echo "$(date) Raven terminou"
