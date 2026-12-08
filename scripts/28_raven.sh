#!/bin/bash
# Raven 1.8.3 sobre ONT >=Q25 (38 Gb, todas as reads l1000). Montagem colapsada (OLC + racon, 2 rodadas de polimento).
# Comparar com Flye: 21_flye_todas (557 Mb, N50 155 kb, BUSCO C 99,6% D 0,3%).
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/28_raven
mkdir -p $W && cd $W
raven -t 24 -p 2 -F raven.gfa \
  $P/02_trim/ont/ONT_clean.q25.l1000.fa.gz > raven.asm.fasta 2> raven.log
echo "$(date) Raven terminou"
