#!/bin/bash
# hifiasm --ont integrado com Hi-C (--h1/--h2: phasing), purga -l 3.
# Reaproveita correção/overlaps (ec.bin/ovlp.*.bin) da corrida -l 0 por symlinks (somente leitura).
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/15_montagem_hic && cd $P/15_montagem_hic
for b in ec.bin ovlp.source.bin ovlp.reverse.bin; do ln -sf $P/06_montagem_prelim/ont_q25.$b ont_q25.$b; done
hifiasm --ont -t 48 -l 3 -o ont_q25 \
   --h1 $P/02_trim/hic/003H0001_1.trim.fq.gz --h2 $P/02_trim/hic/003H0001_2.trim.fq.gz \
   $P/02_trim/ont/ONT_clean.q25.l1000.fq.gz
for g in ont_q25.hic.p_ctg ont_q25.hic.hap1.p_ctg ont_q25.hic.hap2.p_ctg; do [[ -f $g.gfa ]] && awk '/^S/{print ">"$2"\n"$3}' $g.gfa > $g.fa; done
echo "hifiasm hic ok"
