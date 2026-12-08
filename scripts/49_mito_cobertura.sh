#!/bin/bash
# Cobertura ONT do mitogenoma v4: mapeia as reads recrutadas (13_mitocurator/reads/ont_mito.fq.gz) ao v4 em dobro
# (circular) e dobra a profundidade (d[i]+d[i+L]). Dois perfis (primários e suplementares): todos os alinhamentos e só os com
# divergência < 3% (tag de; organela). Histograma de de: pico em ~0% (organela), pico em ~7,5% (cópias nucleares), vale em 3-3,5%.
# Uso: setsid nohup bash scripts/49_mito_cobertura.sh > logs/49_mito_cobertura.log 2>&1 < /dev/null &
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria; O=$W/13_mitocurator/cobertura
MM=/opt/apps/minimap2/minimap2; ST=~/bin/anaconda3/envs/mitocurator/bin/samtools
T=${T:-24}
mkdir -p $O; cd $O
seqkit seq -w0 $W/10_final/Mmer_mitogenoma_v4.fasta | awk '/^>/{print; next}{print $0 $0}' > v4_x2.fa
$MM -ax map-ont -t $T -K 200M --secondary=no v4_x2.fa $W/13_mitocurator/reads/ont_mito.fq.gz 2> mm.log \
  | $ST view -@4 -b -F 0x104 - | $ST sort -@4 -o aln.bam -
$ST index aln.bam
$ST depth -a -J aln.bam > depth_todas_x2.tsv
$ST view -b -e '[de]<0.03' aln.bam | $ST depth -a -J - > depth_organela_x2.tsv
$ST flagstat aln.bam > flagstat.txt
echo "49 cobertura ok"
