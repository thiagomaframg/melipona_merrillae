#!/bin/bash
# Cópia de 67_curadoria_pos.sh para os scaffolds finais (69_final). Único ajuste: o 'juicer pre' usa juicer.agp
# (curado.agp + o trecho removido como última sequência) e o Pretext descarta os pares que caem nesse trecho.
# .assembly/pares -> imagens (67_plot_*.py) -> .pretext -> BUSCO. Etapas idempotentes, cada uma sob guard_mem.sh.
# Uso: setsid nohup bash scripts/69_pos.sh > logs/69_pos.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:$PATH
GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-40}; T=${T:-16}
BIN_HIC=$P/65_hic_yahs/yahs.bin; CTG=$P/65_hic_yahs/contigs.fa.fai; D=$P/69_final
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
run_stage() {  # run_stage <etapa>
  cd $D
  case $1 in
  pre)    [ -s out_JBAT.txt ] && [ -s out_JBAT.assembly ] && return 0
          juicer pre -a -o out_JBAT.tmp $BIN_HIC juicer.agp $CTG 2> out_JBAT.log
          mv out_JBAT.tmp.liftover.agp out_JBAT.liftover.agp
          for x in assembly txt; do mv out_JBAT.tmp.$x out_JBAT.$x; done ;;
  plot)   $E/cooler/bin/python $P/scripts/67_plot_hic.py $D
          $E/cooler/bin/python $P/scripts/67_plot_juncoes.py $D ;;
  pretext) [ -s curado.pretext ] && return 0
          [ -s curado.fa.fai ] || samtools faidx curado.fa
          juicer pre $BIN_HIC juicer.agp $CTG 2> pretext_juicer.log \
          | awk -v OFS='\t' 'BEGIN{print "@HD\tVN:1.6\tSO:unsorted"}
              NR==FNR{tem[$1]=1; print "@SQ\tSN:"$1"\tLN:"$2; next}
              !($2 in tem) || !($6 in tem){fora++; next}
              {n++; print "p"n,65+($1?16:0),$2,$3,60,"50M","=",$7,0,"*","*"; print "p"n,129+($5?16:0),$6,$7,60,"50M","=",$3,0,"*","*"}
              END{print "pares escritos: " n+0 "; no trecho removido: " fora+0 > "/dev/stderr"}' curado.fa.fai - \
          | PretextMap -o curado.tmp.pretext --sortby length --mapq 10 > pretext.log 2>&1
          mv curado.tmp.pretext curado.pretext ;;
  busco)  ls busco/hym12/short_summary*.txt > /dev/null 2>&1 && return 0
          source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
          mkdir -p busco && cd busco
          busco -i ../curado.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads -o hym12 -f > busco.log 2>&1 ;;
  esac
}
stage() {  # stage <etapa> <MemAvailable mínima p/ iniciar>
  local st=$1 need=$2 tries=0 pid gpid rc grc av
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $D/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/69_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && return 1; sleep 120
      else log "$st: ERRO (rc=$rc), ver $D/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
stage pre 15; stage plot 15; stage pretext 12; stage busco 20
log "69 pos ok"
