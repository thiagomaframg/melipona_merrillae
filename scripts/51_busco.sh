#!/bin/bash
# BUSCO hymenoptera_odb12 na montagem com os contigs quebrados (mesmos parâmetros de 47_curadoria_pos.sh)
set -euo pipefail
D=~/projetos/asf/seminigra/51_montagem_quebrada
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate busco
mkdir -p $D/busco && cd $D/busco
busco -i ../scaffolds.fa -l hymenoptera_odb12 -m genome -c 24 --offline --download_path /data/busco_downloads -o hym12 -f > busco.log 2>&1
echo "$(date) ok" > ../busco.done
