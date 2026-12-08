#!/bin/bash
# YaHS SEM correção (quebra) de contigs (--no-contig-ec) sobre a grade C purgada, reaproveitando contigs.fa e yahs.bin de 41_hic_yahs_C
# (mesmos pares Hi-C), para comparar com a rodada default. Etapas: yahs -> juicer pre -> .hic (mín. 25 kb) -> imagens (44_plot_hic_C.py).
# Etapas idempotentes, cada uma sob guard_mem.sh (limite GUARD_MIN GB), com repetição se o guard matar.
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:$PATH
GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-40}
A=$P/41_hic_yahs_C; D=$P/45_yahs_noec_C; mkdir -p $D; JAR=~/bin/juicer_tools.jar
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
run_stage() {
  cd $D
  case $1 in
  yahs)  [ -s stats_scaffolds.txt ] && return 0
         ln -sf $A/contigs.fa contigs.fa; ln -sf $A/contigs.fa.fai contigs.fa.fai
         yahs --no-contig-ec -e GATC,GANTC -o yahs contigs.fa $A/yahs.bin > yahs.log 2>&1
         seqkit stats -a $A/yahs_scaffolds_final.fa yahs_scaffolds_final.fa > stats_scaffolds.tmp
         mv stats_scaffolds.tmp stats_scaffolds.txt ;;
  pre)   [ -s out_JBAT.txt ] && [ -s out_JBAT.assembly ] && return 0
         juicer pre -a -o out_JBAT.tmp $A/yahs.bin yahs_scaffolds_final.agp contigs.fa.fai 2> out_JBAT.log
         mv out_JBAT.tmp.liftover.agp out_JBAT.liftover.agp
         for x in assembly txt; do mv out_JBAT.tmp.$x out_JBAT.$x; done ;;
  hic)   [ -s out_JBAT.hic ] && return 0
         grep PRE_C_SIZE out_JBAT.log | awk '{print $2" "$3}' > out_JBAT.chrom.sizes
         java -Xmx24G -jar $JAR pre -r 2500000,1000000,500000,250000,100000,50000,25000 out_JBAT.txt out_JBAT.tmp.hic out_JBAT.chrom.sizes > hic_pre.log 2>&1
         mv out_JBAT.tmp.hic out_JBAT.hic ;;
  plot)  $E/cooler/bin/python $P/scripts/44_plot_hic_C.py $D ;;
  esac
}
stage() {  # stage <nome> <MemAvailable mínima p/ iniciar>
  local st=$1 need=$2 tries=0 pid gpid rc grc av
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $D/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/45_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && return 1; sleep 120
      else log "$st: ERRO (rc=$rc), ver $D/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
stage yahs 20
stage pre  25
stage hic  30
stage plot 20
log "45 ok"
