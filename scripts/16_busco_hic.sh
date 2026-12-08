#!/bin/bash
# BUSCO v6 (env "busco") em p_ctg, hap1 e hap2 da corrida hifiasm+Hi-C, hymenoptera_odb12, offline
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $P/15_montagem_hic/busco && cd $P/15_montagem_hic/busco
for g in p_ctg hap1.p_ctg hap2.p_ctg; do
  busco -i ../ont_q25.hic.$g.fa -l hymenoptera_odb12 -m genome -c 32 \
        --offline --download_path /data/busco_downloads -o hic_${g//./_}_hym12 -f
done
