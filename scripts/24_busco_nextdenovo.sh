#!/bin/bash
# BUSCO (hymenoptera_odb12) na montagem NextDenovo modo ont (24_nextdenovo). Mesmo protocolo do 22_busco_flye_todas.sh.
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/24_nextdenovo/busco && cd $P/24_nextdenovo/busco
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
busco -i ../rundir/03.ctg_graph/nd.asm.fasta -l hymenoptera_odb12 -m genome -c 24 --offline --download_path /data/busco_downloads -o final_hym12 -f
