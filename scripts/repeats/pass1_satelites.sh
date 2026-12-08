#!/bin/bash
# Passo 1 (modelo: capixaba/anotacao/repeats/run_repeatmodeler_repeatmasker_final_v2.sh): RepeatMasker com biblioteca de satélites, hard-mask.
# Uso: pass1_satelites.sh <biblioteca.fa> <pasta_saida> [PA]
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/44_repeats_anotacao
LIB=$(readlink -f $1); OUT=$2; PA=${3:-8}
mkdir -p $W/$OUT; cd $W/$OUT
ln -sf $P/41_hic_yahs_C/contigs.fa Mmer.fasta
/data/RepeatMasker/RepeatMasker -pa $PA -engine ncbi -lib $LIB -dir . -gff -html -a Mmer.fasta > repeatmasker.log 2>&1
echo "$(date) ok" > pass1.done
