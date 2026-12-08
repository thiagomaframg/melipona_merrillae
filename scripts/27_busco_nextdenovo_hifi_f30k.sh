#!/bin/bash
# BUSCO (hymenoptera_odb12) na montagem NextDenovo modo hifi (27_nextdenovo_hifi_f30k). Mesmo protocolo do 22_busco_flye_todas.sh.
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/27_nextdenovo_hifi_f30k/busco && cd $P/27_nextdenovo_hifi_f30k/busco
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
busco -i ../rundir/03.ctg_graph/nd.asm.fasta -l hymenoptera_odb12 -m genome -c 24 --offline --download_path /data/busco_downloads -o final_hym12 -f
