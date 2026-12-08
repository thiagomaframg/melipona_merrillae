#!/bin/bash
# Depois do passo 2: buildSummary, divergência Kimura e genoma soft-mask combinado (satélites + passo 2).
# Variáveis: PASS2 (pasta do passo 2, padrão pass2) e TAB (pasta de tabelas, padrão tabelas).
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/44_repeats_anotacao; T=$W/${TAB:-tabelas}; D2=$W/${PASS2:-pass2}
U=/data/RepeatMasker/util
S1=$W/pass1_v0/Mmer.fasta; S2=$D2/Mmer.satellite_hardmasked.fasta
mkdir -p $T; cd $T
perl $U/buildSummary.pl $S1.out > passo1.summary.txt 2> buildSummary_passo1.err
perl $U/buildSummary.pl $S2.out > passo2.summary.txt 2> buildSummary_passo2.err
perl $U/calcDivergenceFromAlign.pl -s passo2.divsum $S2.align > calcDiv_passo2.log 2>&1
perl $U/calcDivergenceFromAlign.pl -s passo1.divsum $S1.align > calcDiv_passo1.log 2>&1
python3 -I ~/projetos/asf/capixaba/anotacao/repeats/reconstruct_final_masked_fasta.py \
    --original $P/41_hic_yahs_C/contigs.fa --interspersed-masked $S2.masked \
    --satellite-out $S1.out --output $D2/Mmer.repeatmasked.softmask.fasta > reconstrucao.log 2>&1
echo "$(date) ok" > pos.done
