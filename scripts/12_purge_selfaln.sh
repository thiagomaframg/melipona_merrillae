#!/bin/bash
# purge_dups: divide o primário -l 3 e faz autoalinhamento (minimap2 -xasm5 -DP)
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs/purge_dups_env/bin
mkdir -p $P/12_purge_dups && cd $P/12_purge_dups
$E/split_fa $P/09_montagem_l3/ont_q25.bp.p_ctg.fa > l3.split.fa
/opt/apps/minimap2/minimap2 -t 24 -xasm5 -DP -f 0.002 l3.split.fa l3.split.fa 2> self.log | gzip -1 > l3.split.self.paf.gz
echo "autoalinhamento ok"
