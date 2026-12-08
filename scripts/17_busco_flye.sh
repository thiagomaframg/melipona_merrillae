#!/bin/bash
# BUSCO v6 (env "busco") na montagem Flye, hymenoptera_odb12, offline (igual aos outros BUSCOs)
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $P/16_montagem_flye/busco && cd $P/16_montagem_flye/busco
busco -i ../assembly.fasta -l hymenoptera_odb12 -m genome -c 24 \
      --offline --download_path /data/busco_downloads -o flye_hym12 -f
