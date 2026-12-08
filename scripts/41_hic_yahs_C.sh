#!/bin/bash
# Hi-C (003H0001, indivíduo diferente do ONT): bwa-mem2 -5SP + samblaster + YaHS (Arima: GATC,GANTC) sobre a grade C purgada
# (38_purge_sat_grade/C_hc62_nhap6_s040/purged.fa). Modelo: 14_hic_map_yahs.sh. Etapas idempotentes (.tmp + mv); cada etapa roda sob guard_mem.sh
# (limite GUARD_MIN GB) e, se o guard matar, espera RAM e repete. Threads: T (default 24, máquina compartilhada).
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:/opt/apps/bwa-mem2/bwa-mem2-2.2.1_x64-linux:$PATH
T=${T:-24}; GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-10}
ASM=$P/38_purge_sat_grade/C_hc62_nhap6_s040/purged.fa
R1=$P/02_trim/hic/003H0001_1.trim.fq.gz; R2=$P/02_trim/hic/003H0001_2.trim.fq.gz
D=$P/41_hic_yahs_C; mkdir -p $D
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }

run_stage() {
  cd $D
  case $1 in
  index) cp -n $ASM contigs.fa; [ -s contigs.fa.bwt.2bit.64 ] || bwa-mem2 index contigs.fa > index.log 2>&1; samtools faidx contigs.fa ;;
  map)   [ -s hic.bam ] && return 0
         bwa-mem2 mem -5SP -t $T contigs.fa $R1 $R2 2> bwa.log | samblaster 2> samblaster.log \
           | samtools view -@ 4 -S -h -b -F 3340 -o hic.tmp.bam -
         mv hic.tmp.bam hic.bam ;;
  yahs)  [ -s yahs_scaffolds_final.fa ] && return 0
         yahs -e GATC,GANTC -o yahs contigs.fa hic.bam > yahs.log 2>&1 ;;
  esac
}
stage() {  # stage <nome> <MemAvailable mínima p/ iniciar>
  local st=$1 need=$2 tries=0 pid gpid rc grc av
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $D/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/41_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 )); then tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && return 1; sleep 120
      else log "$st: ERRO (rc=$rc), ver $D/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
stage index 20
stage map   35
stage yahs  20
seqkit stats -a $D/contigs.fa $D/yahs_scaffolds_final.fa | tee $D/stats_scaffolds.txt
log "hic yahs C ok"
