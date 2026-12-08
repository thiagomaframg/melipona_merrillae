#!/bin/bash
# Conferências da 75_final: mapa .pretext (mesmos pares do yahs.bin, com o contig editado em três partes no
# juicer.agp) e BUSCO. Como em 69_pos.sh, cada etapa roda sob guard_mem.sh. Saídas prontas são puladas.
# Uso: bash scripts/75_pos.sh
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:$PATH
GUARD_MIN=${GUARD_MIN:-9}; T=${T:-16}
BIN_HIC=$P/65_hic_yahs/yahs.bin; CTG=$P/65_hic_yahs/contigs.fa.fai; D=$P/75_final
SELF=$(readlink -f "$0")
log() { echo "$(date '+%F %T') $*"; }
run_stage() {  # run_stage <etapa>
  cd $D
  case $1 in
  pretext) [ -s curado.pretext ] && return 0
          juicer pre $BIN_HIC juicer.agp $CTG 2> pretext_juicer.log \
          | awk -v OFS='\t' 'BEGIN{print "@HD\tVN:1.6\tSO:unsorted"}
              NR==FNR{tem[$1]=1; print "@SQ\tSN:"$1"\tLN:"$2; next}
              !($2 in tem) || !($6 in tem){fora++; next}
              {n++; print "p"n,65+($1?16:0),$2,$3,60,"50M","=",$7,0,"*","*"; print "p"n,129+($5?16:0),$6,$7,60,"50M","=",$3,0,"*","*"}
              END{print "pares escritos: " n+0 "; nos trechos removidos: " fora+0 > "/dev/stderr"}' curado.fa.fai - \
          | PretextMap -o curado.tmp.pretext --sortby length --mapq 10 > pretext.log 2>&1
          mv curado.tmp.pretext curado.pretext ;;
  busco)  ls busco/hym12/short_summary*.txt > /dev/null 2>&1 && return 0
          source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
          mkdir -p busco && cd busco
          busco -i ../curado.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads -o hym12 -f > busco.log 2>&1 ;;
  esac
}
stage() {  # stage <etapa>
  local st=$1 pid rc=0
  log "$st: iniciando"
  setsid bash "$SELF" __stage $st > $D/$st.out 2>&1 & pid=$!
  bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/75_guard.log 2>&1 &
  wait $pid || rc=$?
  if (( rc == 0 )); then log "$st: ok"; else log "$st: ERRO (rc=$rc), ver $D/$st.out e logs/75_guard.log"; return 1; fi
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
stage pretext; stage busco
log "75 pos ok"
