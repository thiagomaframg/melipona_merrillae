#!/bin/bash
export PATH=~/bin/anaconda3/envs/yahs/bin:$PATH
samtools view -@ 8 /home/thiagomafra/projetos/asf/seminigra/41_hic_yahs_C/hic.bam | awk -F'\t' -v B=50000 '{
  r=$3; b=int(($4-1)/B); k=r"\t"b
  tot[k]++
  if($5>=10){q10[k]++; if($7!="=" && $7!=r) inter[k]++}
  else if($5==0) q0[k]++
  if($7!="=" && $7!=r) intertot[k]++
} END{for(k in tot) print k, tot[k], q10[k]+0, q0[k]+0, inter[k]+0, intertot[k]+0}' OFS='\t' > bins50k.tsv
echo done > bamscan.done
