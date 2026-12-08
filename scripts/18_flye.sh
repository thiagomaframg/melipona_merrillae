#!/bin/bash
# Flye (modo padrão: colapsa haplótipos próximos) em ONT >=Q25; tamanho do genoma ~800m.
# --asm-coverage 25: disjigtigs só com as reads mais longas (~20 Gb) para limitar memória/tempo.
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/18_flye && cd $P
~/bin/Flye/bin/flye --nano-hq 02_trim/ont/ONT_clean.q25.l1000.fq.gz \
   --genome-size 800m --asm-coverage 25 --threads 40 --out-dir 18_flye/out
echo "flye ok"
