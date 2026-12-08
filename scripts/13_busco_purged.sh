#!/bin/bash
# BUSCO v6 (env mamba "busco") na montagem purgada (-l 3 + purge_dups), hymenoptera_odb12, offline
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $P/12_purge_dups/busco && cd $P/12_purge_dups/busco
busco -i ../purged.fa -l hymenoptera_odb12 -m genome -c 32 \
      --offline --download_path /data/busco_downloads -o purged_hym12 -f
