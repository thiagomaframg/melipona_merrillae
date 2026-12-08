#!/bin/bash
set -euo pipefail
P=~/projetos/asf/seminigra
mkdir -p $P/21_flye_todas/busco && cd $P/21_flye_todas/busco
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
busco -i ../out/assembly.fasta -l hymenoptera_odb12 -m genome -c 24 --offline --download_path /data/busco_downloads -o final_hym12 -f
