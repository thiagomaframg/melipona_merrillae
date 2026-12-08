#!/bin/bash
# Hi-C na montagem nova (64_pontas_cortadas/contigs.fa): bwa-mem2 -5SP + samblaster (como 41_hic_yahs_C.sh),
# YaHS --no-contig-ec -e GATC,GANTC direto do BAM (versão adotada em 45_yahs_noec_C) e juicer pre -a.
# Mapas e curadoria ficam para depois. Etapas idempotentes, sob guard_mem.sh, com repetição se o guard matar.
# Uso: setsid nohup bash scripts/65_hic_yahs.sh > logs/65_hic.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:/opt/apps/bwa-mem2/bwa-mem2-2.2.1_x64-linux:$PATH
T=${T:-32}; GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-10}
ASM=$P/64_pontas_cortadas/contigs.fa
R1=$P/02_trim/hic/003H0001_1.trim.fq.gz; R2=$P/02_trim/hic/003H0001_2.trim.fq.gz
D=$P/65_hic_yahs; EST=$P/logs/65_estado
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }

run_stage() {
  cd $D
  case $1 in
  index) [ -s index.ok ] && return 0
         cp $ASM contigs.fa; samtools faidx contigs.fa; bwa-mem2 index contigs.fa > index.log 2>&1; echo ok > index.ok ;;
  map)   [ -s hic.bam ] && return 0
         bwa-mem2 mem -5SP -t $T contigs.fa $R1 $R2 2> bwa.log | samblaster 2> samblaster.log \
           | samtools view -@ 4 -S -h -b -F 3340 -o hic.tmp.bam -
         mv hic.tmp.bam hic.bam ;;
  yahs)  [ -s stats_scaffolds.txt ] && return 0
         yahs --no-contig-ec -e GATC,GANTC -o yahs contigs.fa hic.bam > yahs.log 2>&1
         seqkit stats -a contigs.fa yahs_scaffolds_final.fa > stats_scaffolds.tmp
         mv stats_scaffolds.tmp stats_scaffolds.txt ;;
  pre)   [ -s out_JBAT.txt ] && [ -s out_JBAT.assembly ] && return 0
         juicer pre -a -o out_JBAT.tmp yahs.bin yahs_scaffolds_final.agp contigs.fa.fai 2> out_JBAT.log
         mv out_JBAT.tmp.liftover.agp out_JBAT.liftover.agp
         for x in assembly txt; do mv out_JBAT.tmp.$x out_JBAT.$x; done ;;
  esac
}
stage() {   # stage <nome> <MemAvailable mínima p/ iniciar, GB>
  local st=$1 need=$2 tries=0 pid gpid rc grc av
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $D/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/65_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 )); then
        tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"
        (( tries >= MAXTRY )) && return 1
        sleep 120
      else log "$st: ERRO (rc=$rc), ver $D/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
mkdir -p $D $EST
rm -f $EST/fim $EST/falhou
trap 's=$?; if [ $s -ne 0 ]; then log "FALHOU (saída $s)"; echo "$s" > $EST/falhou; fi' EXIT
stage index 35
stage map   35
stage yahs  20
stage pre   25
cat $D/stats_scaffolds.txt
touch $EST/fim
log "65 ok"
