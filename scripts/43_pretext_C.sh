#!/bin/bash
# Mapa de contatos .pretext (PretextView) dos scaffolds YaHS da grade C: pares do yahs.bin (juicer pre, coordenadas de scaffold)
# -> SAM mínimo em pipe (sem arquivo intermediário) -> PretextMap (pouca RAM, ~2 GB). Roda sob guard_mem.sh e repete se o guard matar.
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:$PATH
GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-40}
D=$P/41_hic_yahs_C; SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
run_stage() {
  cd $D
  [ -s yahs_scaffolds_final.pretext ] && return 0
  [ -s yahs_scaffolds_final.fa.fai ] || samtools faidx yahs_scaffolds_final.fa
  juicer pre yahs.bin yahs_scaffolds_final.agp contigs.fa.fai 2> pretext_juicer.log \
  | awk -v OFS='\t' 'BEGIN{print "@HD\tVN:1.6\tSO:unsorted"}
      NR==FNR{print "@SQ\tSN:"$1"\tLN:"$2; next}
      {n++; print "p"n,65+($1?16:0),$2,$3,60,"50M","=",$7,0,"*","*"; print "p"n,129+($5?16:0),$6,$7,60,"50M","=",$3,0,"*","*"}' \
      yahs_scaffolds_final.fa.fai - \
  | PretextMap -o yahs_scaffolds_final.tmp.pretext --sortby length --mapq 10 > pretext.log 2>&1
  mv yahs_scaffolds_final.tmp.pretext yahs_scaffolds_final.pretext
}
if [ "${1:-}" = "__stage" ]; then run_stage; exit 0; fi
tries=0
while :; do
  av=$(avail)
  if (( av >= 12 )); then
    log "pretext: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
    setsid bash "$SELF" __stage > $D/pretext.out 2>&1 & pid=$!
    bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/43_guard.log 2>&1 & gpid=$!
    rc=0; wait $pid || rc=$?; grc=0
    if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
    if (( rc == 0 )); then log "pretext: ok"; exit 0; fi
    if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "pretext: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && exit 1; sleep 120
    else log "pretext: ERRO (rc=$rc), ver $D/pretext.out e pretext.log"; exit 1; fi
  else sleep 60; fi
done
