#!/bin/bash
# Investiga por que o Raven 40x tem só 315 Mb (de 833 Mb): mapeia uma amostra de reads (~2x) nas montagens
# Raven 40x/30x/20x e Flye, e alinha Flye x Raven 40x para ver o que o Flye tem a mais.
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/32_investigacao; cd $W
MM=/opt/apps/minimap2/minimap2
declare -A ASM=( [raven40]=$P/31_raven_M_long40x/raven.asm.fasta [raven30]=$P/30_raven_M_long30x/raven.asm.fasta
                 [raven20]=$P/29_raven_M_long20x/raven.asm.fasta [flye]=$P/21_flye_todas/out/assembly.fasta )
if [ ! -s amostra.fa.gz ]; then
  echo "$(date) amostrando reads"; seqkit sample -p 0.05 -s 7 -j 8 $P/02_trim/ont/ONT_clean.q25.l1000.fa.gz | pigz -p 8 -1 > amostra.fa.gz
fi
seqkit stats -j 8 amostra.fa.gz | tee amostra_stats.txt
for k in raven40 raven30 raven20 flye; do
  [ -s map_$k.paf ] && continue
  echo "$(date) mapeando em $k"
  $MM -x map-ont -t 16 --secondary=no -I 8G ${ASM[$k]} amostra.fa.gz > map_$k.paf.tmp 2> map_$k.log && mv map_$k.paf.tmp map_$k.paf
done
if [ ! -s flye_vs_raven40.paf ]; then
  echo "$(date) alinhando Flye x Raven 40x"
  $MM -x asm10 -t 16 --secondary=no ${ASM[raven40]} ${ASM[flye]} > flye_vs_raven40.paf.tmp 2> flye_vs_raven40.log && mv flye_vs_raven40.paf.tmp flye_vs_raven40.paf
fi
echo "$(date) fim"
