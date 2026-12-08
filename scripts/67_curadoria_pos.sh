#!/bin/bash
# Cópia de 47_curadoria_pos.sh para a montagem nova. Pós-curadoria (67_curadoria/{moderada,estrita}): .assembly/pares (juicer pre -a) -> imagens (44_plot_hic_C.py) -> .pretext -> BUSCO.
# Etapas idempotentes, cada uma sob guard_mem.sh (GUARD_MIN GB), com repetição se o guard matar.
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:$PATH
GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-40}; T=${T:-16}
BIN_HIC=$P/65_hic_yahs/yahs.bin; CTG=$P/65_hic_yahs/contigs.fa.fai; D=$P/67_curadoria
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
run_stage() {  # run_stage <etapa> <versao>
  local V=$2; cd $D/$V
  case $1 in
  pre)    [ -s out_JBAT.txt ] && [ -s out_JBAT.assembly ] && return 0
          juicer pre -a -o out_JBAT.tmp $BIN_HIC curado.agp $CTG 2> out_JBAT.log
          mv out_JBAT.tmp.liftover.agp out_JBAT.liftover.agp
          for x in assembly txt; do mv out_JBAT.tmp.$x out_JBAT.$x; done ;;
  plot)   $E/cooler/bin/python $P/scripts/67_plot_hic.py $D/$V
          if [ $V = estrita ]; then $E/cooler/bin/python $P/scripts/67_plot_juncoes.py $D/$V; fi ;;   # zoom das junções (a moderada tem scaffolds demais)
  pretext) [ -s curado.pretext ] && return 0
          [ -s curado.fa.fai ] || samtools faidx curado.fa
          juicer pre $BIN_HIC curado.agp $CTG 2> pretext_juicer.log \
          | awk -v OFS='\t' 'BEGIN{print "@HD\tVN:1.6\tSO:unsorted"}
              NR==FNR{print "@SQ\tSN:"$1"\tLN:"$2; next}
              {n++; print "p"n,65+($1?16:0),$2,$3,60,"50M","=",$7,0,"*","*"; print "p"n,129+($5?16:0),$6,$7,60,"50M","=",$3,0,"*","*"}' curado.fa.fai - \
          | PretextMap -o curado.tmp.pretext --sortby length --mapq 10 > pretext.log 2>&1
          mv curado.tmp.pretext curado.pretext ;;
  busco)  [ -s busco/hym12/short_summary*.txt ] 2>/dev/null && return 0
          source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
          mkdir -p busco && cd busco
          busco -i ../curado.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads -o hym12 -f > busco.log 2>&1 ;;
  esac
}
stage() {  # stage <etapa> <versao> <MemAvailable mínima p/ iniciar>
  local st=$1 v=$2 need=$3 tries=0 pid gpid rc grc av
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$v/$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st $v > $D/$v/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/67_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$v/$st: ok"; return 0; fi
      if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "$v/$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && return 1; sleep 120
      else log "$v/$st: ERRO (rc=$rc), ver $D/$v/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2 $3; exit 0; fi
VERSOES=${VERSOES:-"estrita moderada"}   # estrita = candidata ao depósito (escolha de 2026-11-25)
for v in $VERSOES; do stage pre $v 15; stage plot $v 15; stage pretext $v 12; stage busco $v 20; done
log "67 pos ok"
