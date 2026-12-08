#!/bin/bash
# Hi-C: mapeia (bwa-mem2 -5SP) nos contigs purgados, remove duplicatas, e escalona com YaHS (Arima: GATC,GANTC)
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:$E/allhic/bin:/opt/apps/bwa-mem2/bwa-mem2-2.2.1_x64-linux:$PATH
D=$P/14_hic_yahs; mkdir -p $D && cd $D
ASM=$P/12_purge_dups/purged.fa
R1=$P/02_trim/hic/003H0001_1.trim.fq.gz; R2=$P/02_trim/hic/003H0001_2.trim.fq.gz
cp -n $ASM contigs.fa
[[ -s contigs.fa.bwt.2bit.64 ]] || bwa-mem2 index contigs.fa
if [[ ! -s hic.bam ]]; then
  bwa-mem2 mem -5SP -t 48 contigs.fa $R1 $R2 2> bwa.log \
    | samblaster 2> samblaster.log \
    | samtools view -@ 8 -S -h -b -F 3340 -o hic.tmp.bam -
  mv hic.tmp.bam hic.bam
fi
samtools faidx contigs.fa
yahs -e GATC,GANTC -o yahs contigs.fa hic.bam > yahs.log 2>&1
echo "yahs ok"
