#!/bin/bash
# Mapeia todas as reads ONT >=Q25 no primário -l 3 (PAF) para cobertura/purge_dups.
# -f 0.002: ignora minimizers mais frequentes (satélites); sem isso o mapeamento é ~10x mais lento.
set -euo pipefail
P=~/projetos/asf/seminigra
cd $P/11_cobertura_l3
/opt/apps/minimap2/minimap2 -x map-ont -t 32 -f 0.002 -K 500m --secondary=no l3.mmi \
   $P/02_trim/ont/ONT_clean.q25.l1000.fa.gz 2> map.log | cut -f1-12 | gzip -1 > ont_q25.vs_l3.paf.gz
echo "mapeamento ok"
