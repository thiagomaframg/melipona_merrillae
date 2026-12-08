#!/bin/bash
# Flye (colapsado) em ONT >=Q25, disjointigs só com as reads mais longas: --asm-coverage 15 (~12 Gb).
# Comparar com 18_flye (--asm-coverage 25, ~20 Gb; N50 249 kb) e 21_flye_todas (todas, N50 155 kb).
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/23_flye_longas && cd $P
~/bin/Flye/bin/flye --nano-hq 02_trim/ont/ONT_clean.q25.l1000.fq.gz \
   --genome-size 800m --asm-coverage 15 --threads 40 --out-dir 23_flye_longas/out
echo "flye ok"
