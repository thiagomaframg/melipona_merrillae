#!/bin/bash
# Passo 2 (modelo capixaba, etapa 3): RepeatMasker com a biblioteca do RepeatModeler + MmerSat03/04
# sobre o genoma com MmerSat01/02 em N; soft-mask. Sem -html (4,6 GB no passo 1).
# Uso: pass2_repeatmasker.sh <biblioteca.fa> [PA] [pasta_saida]   (cada PA usa 4 threads)
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/44_repeats_anotacao
LIB=$(readlink -f $1); PA=${2:-8}; OUT=${3:-pass2}
mkdir -p $W/$OUT; cd $W/$OUT
ln -sf $W/pass1_v0/Mmer.fasta.masked Mmer.satellite_hardmasked.fasta
/data/RepeatMasker/RepeatMasker -pa $PA -engine ncbi -lib $LIB -dir . -xsmall -gff -a Mmer.satellite_hardmasked.fasta > repeatmasker.log 2>&1
echo "$(date) ok" > pass2.done
