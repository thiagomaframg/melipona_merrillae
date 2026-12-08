#!/bin/bash
# Mapeia subamostra das reads ONT Q25 nos contigs primários da montagem preliminar e mede cobertura por contig
set -euo pipefail
P=~/projetos/asf/seminigra
cd $P/06_montagem_prelim
[[ -s sub1p5M.fa.gz ]] || seqkit head -n 1500000 $P/02_trim/ont/ONT_clean.q25.l1000.fq.gz | seqkit fq2fa -o sub1p5M.fa.gz
/opt/apps/minimap2/minimap2 -x map-ont -t 32 -I 4g -K 500m --secondary=no \
   ont_q25.bp.p_ctg.fa sub1p5M.fa.gz 2> map.log | cut -f1-12 | gzip > sub1p5M.vs_pctg.paf.gz
echo "mapeamento ok"
