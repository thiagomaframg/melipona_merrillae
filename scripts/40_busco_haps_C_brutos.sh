#!/bin/bash
# BUSCO hymenoptera_odb12 nos haplótipos BRUTOS (sem purge) da grade C (37_grade/C_hc62_nhap6_s040), em paralelo (8 threads cada).
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
cd $P/37_grade/C_hc62_nhap6_s040/busco_haps
for h in hap1 hap2; do
  busco -i ../ont_q25.bp.$h.p_ctg.fa -l hymenoptera_odb12 -m genome -c 8 --offline --download_path /data/busco_downloads -o ${h}_hym12 -f > busco_$h.log 2>&1 &
done
wait
echo "ok"
