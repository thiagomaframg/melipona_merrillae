#!/bin/bash
# Sensibilidade do purge_dups aos cortes de cobertura (60_purge/C_hc62_nhap6_s040).
# Reaproveita PB.base.cov e filtered.self.paf.gz (sem remapear nem realinhar); mesmos parâmetros do script 60
# (purge_dups -2; get_seqs sem -e; BUSCO hymenoptera_odb12). Nada é escrito em 60_purge/.
# V0 = cutoffs atual (controle); V1-V3 = pedidos; V4 = -m 40, vale do histograma fora de satellite_regions.bed.
# Uso: bash scripts/88_purge_cortes.sh > logs/88_purge_cortes.log 2>&1
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs/purge_dups_env/bin
PY=~/bin/anaconda3/bin/python3
IN=$P/60_purge/C_hc62_nhap6_s040
F=$P/57_hifiasm_porechop/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.fa
O=$P/88_purge_cortes
EST=$P/logs/88_estado
GLOG=$P/logs/88_guard.log
T=${T:-16}               # 16 e não 32: servidor compartilhado; não altera o resultado do BUSCO
MAXTRY=${MAXTRY:-30}
SELF=$(readlink -f "$0")
VARS="V0 V1 V2 V3 V4"
declare -A MID=([V1]=45 [V2]=35 [V3]=55 [V4]=40)

avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }

run_stage() {   # run_stage <purge|busco> <variante>
  local st=$1 v=$2
  mkdir -p $O/$v; cd $O/$v
  case $st in
  purge)
    [ -e .purge_ok ] && return 0
    if [ $v = V0 ]; then cp $IN/cutoffs cutoffs
    else $E/calcuts -l 5 -m ${MID[$v]} -u 189 > cutoffs 2> calcuts.log; fi
    $E/purge_dups -2 -T cutoffs -c $IN/PB.base.cov $IN/filtered.self.paf.gz > dups.bed 2> purge.log
    $E/get_seqs dups.bed $F > /dev/null 2> getseqs.log     # SEM -e
    touch .purge_ok ;;
  busco)
    set +u; source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco; set -u
    mkdir -p busco && cd busco
    busco -i ../purged.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads -o purged_hym12 -f > busco.log 2>&1 ;;
  esac
}

stage() {   # stage <etapa> <variante> <GB p/ iniciar> <GB mínimo do guard>
  local st=$1 v=$2 need=$3 gmin=$4 tries=0 lastlog=0 pid gpid rc grc av now
  mkdir -p $O/$v
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st $v: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st $v > $O/$v/$st.out 2>&1 &
      pid=$!
      bash $P/scripts/guard_mem.sh $pid $gmin >> $GLOG 2>&1 &
      gpid=$!
      rc=0; wait $pid || rc=$?
      sleep 3     # dá tempo ao guard de sair depois de matar o job (senão a morte por RAM parece erro real)
      grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st $v: ok"; return 0; fi
      if (( grc == 1 )); then
        tries=$((tries+1)); log "$st $v: morto pelo guard (RAM); tentativa $tries/$MAXTRY"
        (( tries >= MAXTRY )) && return 1
        sleep 120
      else
        log "$st $v: ERRO (rc=$rc), ver $O/$v/$st.out"; return 1
      fi
    else
      now=$(date +%s)
      if (( now - lastlog > 900 )); then log "$st $v: aguardando MemAvailable>=${need}GB (agora ${av}GB)"; lastlog=$now; fi
      sleep 30
    fi
  done
}

if [ "${1:-}" = "__stage" ]; then run_stage $2 $3; exit 0; fi

mkdir -p $O $EST
rm -f $EST/fim $EST/falhou
trap 's=$?; if [ $s -ne 0 ]; then log "FALHOU (saída $s)"; echo "$s" > $EST/falhou; fi' EXIT

for v in $VARS; do stage purge $v 5 3; done

# controle: V0 tem de reproduzir a purga atual byte a byte
for f in dups.bed purged.fa hap.fa; do
  a=$(md5sum < $IN/$f); b=$(md5sum < $O/V0/$f)
  echo "$f atual=${a%% *} V0=${b%% *} $([ "$a" = "$b" ] && echo IGUAL || echo DIFERENTE)"
done | tee $O/controle_md5.txt
if grep -q DIFERENTE $O/controle_md5.txt; then log "V0 não reproduz a purga atual"; exit 1; fi

# métricas sem BUSCO (parcial), antes da fila do BUSCO
$PY -I $P/scripts/88_metricas.py $VARS

# BUSCO: purged.fa com md5 igual ao de um já avaliado reaproveita o resultado
declare -A VISTO
VISTO[$(md5sum < $IN/purged.fa | cut -d' ' -f1)]=$IN/busco
for v in $VARS; do
  m=$(md5sum < $O/$v/purged.fa | cut -d' ' -f1)
  if [ -n "${VISTO[$m]:-}" ]; then
    echo "${VISTO[$m]}" > $O/$v/busco_reaproveitado.txt
    log "busco $v: purged.fa idêntico, reaproveita ${VISTO[$m]}"
    continue
  fi
  if ! ls $O/$v/busco/purged_hym12/short_summary*.json > /dev/null 2>&1; then stage busco $v 18 5; fi
  VISTO[$m]=$O/$v/busco
done

$PY -I $P/scripts/88_metricas.py $VARS
touch $EST/fim
log "88 ok"
