#!/bin/bash
# Pós-YaHS da grade C (41_hic_yahs_C): BUSCO hymenoptera_odb12 nos scaffolds + mapa de contatos (.hic p/ Juicebox).
# Etapas (STAGES, default "busco pre hic"): idempotentes; cada uma roda sob guard_mem.sh (GUARD_MIN GB) e repete se o guard matar.
# Rodar em 2 instâncias paralelas: STAGES="busco" e STAGES="pre hic".
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:$PATH
T=${T:-16}; GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-10}; STAGES=${STAGES:-"busco pre hic"}
D=$P/41_hic_yahs_C; JAR=~/bin/juicer_tools.jar
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
run_stage() {
  cd $D
  case $1 in
  busco) [ -s busco/scaffolds_hym12/short_summary*.txt ] 2>/dev/null && return 0
         source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
         mkdir -p busco && cd busco
         busco -i ../yahs_scaffolds_final.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads \
           -o scaffolds_hym12 -f > busco.log 2>&1 ;;
  pre)   [ -s out_JBAT.txt ] && [ -s out_JBAT.assembly ] && return 0
         juicer pre -a -o out_JBAT.tmp yahs.bin yahs_scaffolds_final.agp contigs.fa.fai 2> out_JBAT.log
         for x in txt assembly; do mv out_JBAT.tmp.$x out_JBAT.$x; done
         mv out_JBAT.tmp.liftover.agp out_JBAT.liftover.agp 2>/dev/null || true ;;
  hic)   [ -s out_JBAT.hic ] && return 0
         grep PRE_C_SIZE out_JBAT.log | awk '{print $2" "$3}' > out_JBAT.chrom.sizes
         # resolução mínima 25 kb: com as resoluções finas (default) o heap de 24 GB estourou (OutOfMemoryError)
         [ -s hic_pre.log ] && cp hic_pre.log hic_pre.log.anterior
         java -Xmx24G -jar $JAR pre -r ${RES:-2500000,1000000,500000,250000,100000,50000,25000} out_JBAT.txt out_JBAT.tmp.hic out_JBAT.chrom.sizes > hic_pre.log 2>&1
         mv out_JBAT.tmp.hic out_JBAT.hic ;;
  esac
}
stage() {  # stage <nome> <MemAvailable mínima p/ iniciar>
  local st=$1 need=$2 tries=0 pid gpid rc grc av
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $D/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/42_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && return 1; sleep 120
      else log "$st: ERRO (rc=$rc), ver $D/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
for s in $STAGES; do
  case $s in busco) stage busco 20 ;; pre) stage pre 25 ;; hic) stage hic 30 ;; esac
done
log "42 ok ($STAGES)"
