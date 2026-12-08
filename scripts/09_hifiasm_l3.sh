#!/bin/bash
# hifiasm --ont com purga de duplicatas (-l 3), reaproveitando correção/overlaps da corrida -l 0 (symlinks, somente leitura)
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/09_montagem_l3 && cd $P/09_montagem_l3
for b in ec.bin ovlp.source.bin ovlp.reverse.bin; do ln -sf $P/06_montagem_prelim/ont_q25.$b ont_q25.$b; done
hifiasm --ont -t 32 -l 3 -o ont_q25 $P/02_trim/ont/ONT_clean.q25.l1000.fq.gz
for g in ont_q25.bp.p_ctg; do [[ -f $g.gfa ]] && awk '/^S/{print ">"$2"\n"$3}' $g.gfa > $g.fa; done
echo "hifiasm l3 ok"
