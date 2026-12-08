#!/bin/bash
# BUSCO v6 (env "busco") no primário do hifiasm --hom-cov 62 (34_hifiasm_homcov62). Mesmo protocolo de 10_busco_l3.sh.
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $P/34_hifiasm_homcov62/busco && cd $P/34_hifiasm_homcov62/busco
busco -i ../ont_q25.bp.p_ctg.fa -l hymenoptera_odb12 -m genome -c 24 \
      --offline --download_path /data/busco_downloads -o p_ctg_hym12 -f
