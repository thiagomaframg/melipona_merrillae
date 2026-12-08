#!/bin/bash
# TRF (2 7 7 80 10 50 2000) em chunks dos contigs (41_hic_yahs_C/contigs.fa) e numa amostra de reads ONT (~1% das reads). Paralelo.
set -uo pipefail
cd ~/projetos/asf/seminigra/43_satelites_busca
if [ ! -d trf_reads/chunks ]; then
  seqkit sample -p 0.2 -s 11 -j 4 ../32_investigacao/amostra.fa.gz | seqkit split2 -s 3000 -O trf_reads/chunks -j 4 >/dev/null 2>&1
fi
run() { f=$1; d=$(dirname $f); b=$(basename $f); [ -s $d/$b.done ] && return; (cd $d && ~/bin/trf $b 2 7 7 80 10 50 2000 -d -h -l 6 > $b.log 2>&1; mv $b.2.7.7.80.10.50.2000.dat $b.dat 2>/dev/null; touch $b.done); }
export -f run
ls trf_contigs/chunks/*.fasta trf_reads/chunks/*.fasta | xargs -P 30 -I{} bash -c 'run {}'
echo fim > trf_all.done
