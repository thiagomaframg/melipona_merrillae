#!/usr/bin/env bash
# Montagem PRELIMINAR (só para medir cobertura/tamanho/haplótipos): hifiasm --ont, reads >=Q25 (~46x), sem purga (-l 0).
set -euo pipefail
P=$HOME/projetos/asf/seminigra; cd $P/06_montagem_prelim
hifiasm --ont -t 48 -l 0 -o ont_q25 $P/02_trim/ont/ONT_clean.q25.l1000.fq.gz
for g in ont_q25.bp.p_ctg ont_q25.bp.hap1.p_ctg ont_q25.bp.hap2.p_ctg; do
  [[ -f $g.gfa ]] && awk '/^S/{print ">"$2"\n"$3}' $g.gfa > $g.fa
done
