#!/bin/bash
# Roda um script sob guard_mem.sh: espera MemAvailable >= NEED GB, lança em grupo próprio e repete se o guard matar.
# Uso: [NEED=14 GUARD_MIN=9 MAXTRY=40] bash scripts/49_com_guard.sh script.sh [args]
set -uo pipefail
P=~/projetos/asf/seminigra
NEED=${NEED:-14}; GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-40}; tries=0
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') [guard] $*"; }
while :; do
  av=$(avail)
  if (( av < NEED )); then sleep 60; continue; fi
  log "$1: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
  setsid bash "$@" & pid=$!
  sleep 1
  bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/49_guard.log 2>&1 & gpid=$!
  rc=0; wait $pid || rc=$?; grc=0
  if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null; else wait $gpid || grc=$?; fi
  (( rc == 0 )) && { log "$1: ok"; exit 0; }
  if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "$1: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && exit 1; sleep 120
  else log "$1: ERRO (rc=$rc)"; exit $rc; fi
done
