#!/bin/bash
# BUSCO v6 (env mamba "busco") no primário da montagem -l 3, hymenoptera_odb12, offline
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $P/09_montagem_l3/busco && cd $P/09_montagem_l3/busco
busco -i ../ont_q25.bp.p_ctg.fa -l hymenoptera_odb12 -m genome -c 24 \
      --offline --download_path /data/busco_downloads -o p_ctg_hym12 -f
