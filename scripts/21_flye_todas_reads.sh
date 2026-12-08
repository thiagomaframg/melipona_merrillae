#!/bin/bash
# Flye (modo padrão: colapsa haplótipos) em ONT >=Q25, usando TODAS as reads (sem --asm-coverage; ~38 Gb)
# na etapa de disjointigs. A rodada anterior (18_flye) usou --asm-coverage 25 (~20 Gb, reads mais longas).
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/21_flye_todas && cd $P
~/bin/Flye/bin/flye --nano-hq 02_trim/ont/ONT_clean.q25.l1000.fq.gz \
   --genome-size 800m --threads 40 --out-dir 21_flye_todas/out
echo "flye ok"
