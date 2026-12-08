#!/bin/bash
# Repetições na montagem nova, em coordenadas de contigs (62_sem_organela/contigs.fa): passos 1 e 2 do RepeatMasker
# com as bibliotecas existentes (sem rodar o RepeatModeler de novo). Mesmos parâmetros de
# 44_repeats_anotacao/scripts/pass1_satelites.sh e pass2_repeatmasker.sh, menos o -html do passo 1.
# Tabelas, soft-mask e conversão para scaffolds ficam para depois do Hi-C.
# Uso: setsid nohup bash scripts/63_repeats.sh > logs/63_repeats.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/63_repeats; EST=$P/logs/63_estado
L=$P/44_repeats_anotacao/lib
ASM=$P/62_sem_organela/contigs.fa
# 2026-11-30: pa 8 -> 6 e guard 9 -> 4 GB (o RepeatMasker usa poucos GB; matá-lo a 9 GB não liberava memória e
# perdia horas); morte por sinal (143/137) agora é repetida; RM_* de tentativas anteriores são apagados.
PA=${PA:-6}; GUARD_MIN=${GUARD_MIN:-4}; MAXTRY=${MAXTRY:-20}
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }

run_stage() {
  case $1 in
  pass1)
    [ -s $W/pass1/pass1.done ] && return 0
    mkdir -p $W/pass1; cd $W/pass1; rm -rf RM_*
    ln -sf $ASM Mmer.fasta
    /data/RepeatMasker/RepeatMasker -pa $PA -engine ncbi -lib $L/MmerSats_v0.fa -dir . -gff -a Mmer.fasta > repeatmasker.log 2>&1
    echo "$(date) ok" > pass1.done ;;
  pass2)
    [ -s $W/pass2/pass2.done ] && return 0
    mkdir -p $W/pass2; cd $W/pass2; rm -rf RM_*
    ln -sf $W/pass1/Mmer.fasta.masked Mmer.satellite_hardmasked.fasta
    /data/RepeatMasker/RepeatMasker -pa $PA -engine ncbi -lib $L/Mmer_passo2_v2.fa -dir . -xsmall -gff -a Mmer.satellite_hardmasked.fasta > repeatmasker.log 2>&1
    echo "$(date) ok" > pass2.done ;;
  esac
}
stage() {   # stage <etapa> <MemAvailable mínima p/ iniciar, GB>
  local st=$1 need=$2 tries=0 pid gpid rc grc av
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $W/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/63_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 || rc == 143 || rc == 137 )); then
        tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"
        (( tries >= MAXTRY )) && return 1
        sleep 120
      else log "$st: ERRO (rc=$rc), ver $W/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
mkdir -p $W $EST
rm -f $EST/fim $EST/falhou
trap 's=$?; if [ $s -ne 0 ]; then log "FALHOU (saída $s)"; echo "$s" > $EST/falhou; fi' EXIT
export PATH=/data/RepeatMasker:/usr/local/bin:$PATH
stage pass1 20
stage pass2 16
touch $EST/fim
log "63 ok"
