#!/bin/bash
# BUSCO v6 (env mamba "busco") na montagem primária preliminar, hymenoptera_odb12, offline
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $P/06_montagem_prelim/busco && cd $P/06_montagem_prelim/busco
busco -i ../ont_q25.bp.p_ctg.fa -l hymenoptera_odb12 -m genome -c 16 \
      --offline --download_path /data/busco_downloads -o p_ctg_hym12 -f
