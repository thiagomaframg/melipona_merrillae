#!/bin/bash
# Teste de pool de indivíduos/haplótipos: espectro de frequência alélica (AF) das reads ONT Q25 no purged.fa.
# 1 indivíduo diploide -> pico AF~0,5; ~4 haplótipos misturados -> picos ~0,25/0,5/0,75.
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs/medaka/bin
export PATH=$E:$PATH
D=$P/17_afs_pool; mkdir -p $D/batches && cd $D
REF=$P/12_purge_dups/purged.fa
[[ -s ref.fa ]] || { cp $REF ref.fa; samtools faidx ref.fa; /opt/apps/minimap2/minimap2 -x map-ont -f 0.002 -d ref.mmi ref.fa 2>/dev/null; }
if [[ ! -s ont.bam.bai ]]; then
  /opt/apps/minimap2/minimap2 -ax map-ont -t 40 -f 0.002 --secondary=no -K 500m ref.mmi $P/02_trim/ont/ONT_clean.q25.l1000.fa.gz 2> map.log \
   | samtools view -@4 -b -F 2308 -q 20 - \
   | samtools sort -@8 -m 2G -T $D/sorttmp -o ont.bam -
  samtools index -@8 ont.bam
fi
# lotes de contigs (24, balanceados por tamanho)
awk 'BEGIN{b=0} {print $1"\t0\t"$2 > "batches/b"(NR%24)".bed"}' ref.fa.fai
ls batches/b*.bed | xargs -P 24 -I{} bash -c '
  b={}; n=$(basename $b .bed)
  bcftools mpileup -Ou -f ref.fa -R $b -q 20 -Q 15 -d 300 -I -a FORMAT/AD 2>/dev/null ont.bam \
  | bcftools query -f "%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n" \
  | awk -F"\t" "{n=split(\$5,a,\",\"); tot=0; mx=0; for(i=1;i<=n;i++){tot+=a[i]; if(i>1&&i<n&&a[i]>mx)mx=a[i]} if(tot>=30&&tot<=100){S++; if(mx>=2){f=mx/tot; H[int(f*50)]++}}} END{print \"S\",S; for(k in H)print \"H\",k/50,H[k]}" > batches/$n.hist'
echo "afs ok"
