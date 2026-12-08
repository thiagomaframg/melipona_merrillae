#!/bin/bash
# BUSCO hymenoptera_odb12 nos scaffolds do YaHS sem quebra de contigs (45_yahs_noec_C, versão de trabalho).
# Roda sob guard_mem.sh e repete se o guard matar.
set -euo pipefail
P=~/projetos/asf/seminigra; D=$P/45_yahs_noec_C
T=${T:-16}; GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-40}; SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
if [ "${1:-}" = "__stage" ]; then
  source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
  mkdir -p $D/busco && cd $D/busco
  busco -i ../yahs_scaffolds_final.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads \
    -o scaffolds_hym12 -f > busco.log 2>&1
  exit 0
fi
tries=0
while :; do
  av=$(avail)
  if (( av >= 20 )); then
    log "busco: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
    setsid bash "$SELF" __stage > $D/busco.out 2>&1 & pid=$!
    bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/46_guard.log 2>&1 & gpid=$!
    rc=0; wait $pid || rc=$?; grc=0
    if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
    if (( rc == 0 )); then log "busco: ok"; exit 0; fi
    if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "busco: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && exit 1; sleep 120
    else log "busco: ERRO (rc=$rc), ver $D/busco.out e busco/busco.log"; exit 1; fi
  else sleep 60; fi
done
