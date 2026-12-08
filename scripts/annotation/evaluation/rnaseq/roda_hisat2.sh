#!/usr/bin/env bash
set -euo pipefail
cd /home/thiagomafra/projetos/asf/seminigra/80_anotacao/avaliacao/rnaseq
G=../../entrada/Mmer_75final_mais_mt.fa
[ -s idx.1.ht2 ] || hisat2-build -p 16 $G idx > hisat2_build.log 2>&1
for s in 002T0001 002T0002 002T0003; do
  [ -s $s.sorted.bam ] && continue
  hisat2 -p 16 --dta -x idx -1 /home/thiagomafra/projetos/asf/seminigra/02_trim/rna/${s}_1.trim.fq.gz \
     -2 /home/thiagomafra/projetos/asf/seminigra/02_trim/rna/${s}_2.trim.fq.gz 2> $s.hisat2.log \
   | samtools sort -@ 8 -o $s.sorted.bam -
  samtools index $s.sorted.bam
done
echo FIM
