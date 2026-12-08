#!/bin/bash
# Recruta, de TODAS as leituras ONT (00_dados/ont/ONT_clean.fq.gz, sem filtro de qualidade nem pré-seleção por
# M. scutellaris), as que chegam a uma das bordas da região controle do mitogenoma. Referência: a parte única da v2
# (sem a repetição). A separação organela x cópias nucleares é feita depois (49_mito_cr_analise.py).
# Uso: setsid nohup bash scripts/49_com_guard.sh scripts/49_mito_cr_reads.sh > logs/49_mito_cr_reads.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria; O=$W/11_regiao_controle
MM=/opt/apps/minimap2/minimap2; ST=~/bin/anaconda3/envs/busco/bin/samtools
T=${T:-14}
mkdir -p $O; cd $O
cp $W/09_anotacao/parte_unica.fa unica.fa
L=$(grep -v '>' unica.fa | tr -d '\n' | wc -c)
echo "$(date '+%F %T') parte única: $L pb"
pigz -dc $P/00_dados/ont/ONT_clean.fq.gz \
  | $MM -a -x map-ont -t $T -K 200M --secondary=no unica.fa - 2> mm.log \
  | $ST view -F 0x104 - \
  | python3 -I -B $P/scripts/49_mito_cr_filtra.py $L borda.fq borda.alinhamentos.tsv
tail -n 3 mm.log
echo "49 cr reads ok"
