#!/bin/bash
# TRF nos contigs finais (64_pontas_cortadas), com os parâmetros de 43_satelites_busca/scripts/run_trf.sh
# (2 7 7 80 10 50 2000 -d -h -l 6) e o mesmo recorte em janelas de 2 Mb. Retomável (marca .done por parte).
# Saída: 63_repeats/final64/trf_contigs/ e arrays_contigs.tsv (entrada das tabelas de repetições).
# Uso: setsid nohup bash scripts/68_trf.sh > logs/68_trf.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/63_repeats/final64; D=$W/trf_contigs/chunks
J=${J:-10}
mkdir -p $D
if [ ! -s $W/trf_contigs/split.ok ]; then
  rm -rf $D; mkdir -p $D
  seqkit sliding -s 2000000 -W 2000000 -g $P/64_pontas_cortadas/contigs.fa | seqkit split2 -p 14 -O $D 2> $W/trf_contigs/split.log
  echo ok > $W/trf_contigs/split.ok
fi
run() { f=$1; d=$(dirname $f); b=$(basename $f); [ -e $d/$b.done ] && return 0
        (cd $d && ~/bin/trf $b 2 7 7 80 10 50 2000 -d -h -l 6 > $b.log 2>&1; mv $b.2.7.7.80.10.50.2000.dat $b.dat; touch $b.done); }
export -f run
ls $D/*.fasta | xargs -P $J -I{} bash -c 'run {}'
[ "$(ls $D/*.fasta | wc -l)" = "$(ls $D/*.done | wc -l)" ]
python3 -I $P/43_satelites_busca/scripts/parse_trf.py $D $W/arrays_contigs.tsv.tmp
mv $W/arrays_contigs.tsv.tmp $W/arrays_contigs.tsv
echo "$(date '+%F %T') trf ok"; echo ok > $W/trf.ok
