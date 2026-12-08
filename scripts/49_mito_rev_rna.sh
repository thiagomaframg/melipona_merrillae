#!/bin/bash
# Realinha o RNA-seq da organela (08_polimento/rna/organela_illumina.fq, já filtrado por mapeamento competitivo) à v3,
# para localizar pontas de transcritos (caudas poli-A cortadas e acúmulo de inícios de leitura).
# Uso: setsid nohup bash scripts/49_com_guard.sh scripts/49_mito_rev_rna.sh > logs/49_mito_rev_rna.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria; O=$W/12_revisao/rna
ST=~/bin/anaconda3/envs/busco/bin/samtools
T=${T:-8}
mkdir -p $O; cd $O
cp $W/10_final/Mmer_mitogenoma_v3.fasta v3.fa
bwa index v3.fa 2> index.log
bwa mem -t $T -k 19 -T 30 v3.fa $W/08_polimento/rna/organela_illumina.fq 2> bwa.log \
  | $ST view -u -F 0x4 - | $ST sort -@ 2 -m 1G -o v3.rna.bam -
$ST index v3.rna.bam
$ST flagstat v3.rna.bam
echo "49 rev rna ok"
