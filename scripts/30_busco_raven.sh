#!/bin/bash
# BUSCO (hymenoptera_odb12) na montagem Raven. Mesmo protocolo do 22_busco_flye_todas.sh.
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/30_raven_M_long30x/busco && cd $P/30_raven_M_long30x/busco
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
busco -i ../raven.asm.fasta -l hymenoptera_odb12 -m genome -c 24 --offline --download_path /data/busco_downloads -o final_hym12 -f
