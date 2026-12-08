#!/bin/bash
# BUSCO v6 (env "busco") nos contigs do Flye (antes do polimento), hymenoptera_odb12, offline
set -euo pipefail
P=~/projetos/asf/seminigra
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $P/18_flye/busco && cd $P/18_flye/busco
busco -i ../out/30-contigger/contigs.fasta -l hymenoptera_odb12 -m genome -c 24 \
      --offline --download_path /data/busco_downloads -o contigs_prepolish_hym12 -f
