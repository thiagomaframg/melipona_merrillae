#!/bin/bash
# Recruta reads ONT (Q25, as mesmas da montagem) com trecho >=500 pb alinhado a mtDNA de Melipona
# (KP202303 e organela de capixaba CQ947, ambas em dobro por serem circulares). Pega organela E cópias nucleares;
# a separação é feita depois. Só leitura em 02_trim.
# Uso: setsid nohup bash scripts/49_mito_reads.sh > logs/49_mito_reads.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/49_mitocondria; R=$W/00_refs; O=$W/03_reads
Q=$P/02_trim/ont/ONT_clean.q25.l1000.fa.gz
MM=/opt/apps/minimap2/minimap2
T=${T:-12}
mkdir -p $O; cd $O
# PARCIAL=1: o mapeamento foi interrompido pelo guard (2026-11-26 01:30); usa o PAF parcial e só os primeiros
# N reads do arquivo (N = soma dos lotes concluídos no minimap2.log). Suficiente para montar a organela.
if [ "${PARCIAL:-0}" = 1 ]; then
  N=$(awk '/worker_pipeline/ && /mapped/{n+=$(NF-1)} END{print n}' minimap2.log)
  awk 'NF>=12' recrutados.paf.tmp > recrutados.paf
  echo "$N" > reads_examinados.txt
  entrada() { zcat $Q | head -n $((2*N)); }
else
  seqkit seq -w0 $R/mito_refs.fa | awk '/^>/{h=$0; next}{print h; print $0 $0}' > $R/mito_refs_x2.fa
  $MM -c -x map-ont -t $T -K 200M --secondary=no $R/mito_refs_x2.fa $Q 2> minimap2.log > recrutados.paf.tmp
  mv recrutados.paf.tmp recrutados.paf
  entrada() { zcat $Q; }
fi
awk '$11>=500{print $1}' recrutados.paf | sort -u > ids.txt
echo "$(date '+%F %T') reads recrutados: $(wc -l < ids.txt)"
set +o pipefail   # head fecha o pipe do zcat no modo parcial
entrada | seqkit grep -j 4 -f ids.txt 2> seqkit.log > recrutados.fa.tmp && mv recrutados.fa.tmp recrutados.fa
set -o pipefail
seqkit stats -a -T recrutados.fa > recrutados.stats.tsv
cat recrutados.stats.tsv
echo "49 reads ok"
