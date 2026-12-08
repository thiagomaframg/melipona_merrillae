#!/bin/bash
# purge_dups com filtro de satélite + BUSCO no primário da montagem com leituras sem adaptador (57_hifiasm_porechop).
# Cópia de 38_purge_sat_grade.sh (mesmas etapas e parâmetros); mudam: entrada, leituras (ONT_porechop), pasta de saída,
# threads (máquina livre) e "rm" e "map" em paralelo. Adoção aprovada pelo usuário em 2026-11-29.
# Uso: nohup setsid bash scripts/60_purge_sat_adaptado.sh > logs/60_purge.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs/purge_dups_env/bin
MM=/opt/apps/minimap2/minimap2
T=${T:-32}
PA=${PA:-10}                # RepeatMasker: -pa N usa ~4N threads com rmblastn
GUARD_MIN=${GUARD_MIN:-9}
MAXTRY=${MAXTRY:-30}
F=$P/57_hifiasm_porechop/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.fa
READS=$P/02_trim/ont/ONT_porechop.q25.l1000.fq.gz
LIB=$P/36_satelite/Sat196_seminigra.fasta
W=$P/60_purge/C_hc62_nhap6_s040
EST=$P/logs/60_estado
SELF=$(readlink -f "$0")
export PATH=/data/RepeatMasker:/usr/local/bin:$PATH

avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }

# ---------------- etapas (rodam em subprocesso: $0 __stage <etapa>) ----------------
run_stage() {
  local st=$1
  mkdir -p $W; cd $W
  case $st in
  rm)
    [ -s satellite_regions.bed ] && return 0
    mkdir -p rm
    RepeatMasker -pa $PA -lib $LIB -dir rm $F > rm/rm.log 2>&1
    local OUT=rm/$(basename $F).out
    # receita de capixaba (todos os hits do .out), com merge de intervalos sobrepostos p/ não contar cobertura em dobro
    awk 'NR>3 {print $5"\t"$6-1"\t"$7}' $OUT | sort -k1,1 -k2,2n \
      | awk 'BEGIN{OFS="\t"} $1==c && $2<=e {if($3>e)e=$3; next} {if(c!="")print c,s,e; c=$1;s=$2;e=$3} END{if(c!="")print c,s,e}' > satellite_regions.tmp
    # só hits da biblioteca de satélite (diagnóstico de cobertura)
    awk 'NR>3 && $11 ~ /^Satellite/ {print $5"\t"$6-1"\t"$7}' $OUT | sort -k1,1 -k2,2n \
      | awk 'BEGIN{OFS="\t"} $1==c && $2<=e {if($3>e)e=$3; next} {if(c!="")print c,s,e; c=$1;s=$2;e=$3} END{if(c!="")print c,s,e}' > sat196_only.bed
    mv satellite_regions.tmp satellite_regions.bed
    local G; G=$(seqkit stats -T $F | awk 'NR==2{print $5}')
    awk -v g=$G '{a+=$3-$2} END{printf "BED todos os hits: %d intervalos, %.1f Mb (%.1f%% do genoma)\n",NR,a/1e6,100*a/g}' satellite_regions.bed > bed_cobertura.txt
    awk -v g=$G '{a+=$3-$2} END{printf "BED só Sat196: %d intervalos, %.1f Mb (%.1f%% do genoma)\n",NR,a/1e6,100*a/g}' sat196_only.bed >> bed_cobertura.txt
    cat bed_cobertura.txt ;;
  map)
    [ -s reads.vs_asm.paf.gz ] && return 0
    $MM -x map-ont -t $T -f 0.002 -K 500m --secondary=no $F $READS 2> map.log | cut -f1-12 | gzip -1 > reads.vs_asm.paf.tmp.gz
    mv reads.vs_asm.paf.tmp.gz reads.vs_asm.paf.gz ;;
  cuts)
    [ -s cutoffs ] && return 0
    $E/pbcstat reads.vs_asm.paf.gz > pbcstat.log 2>&1
    $E/calcuts PB.stat > cutoffs.tmp 2> calcuts.log
    mv cutoffs.tmp cutoffs; cat calcuts.log; echo "cortes: $(cat cutoffs)" ;;
  self)
    [ -s split.self.paf.gz ] && return 0
    [ -s split.fa ] || { $E/split_fa $F > split.tmp.fa && mv split.tmp.fa split.fa; }
    # autoalinhamento como no capixaba: -x asm5, sem -DP e sem -f
    $MM -t $T -x asm5 split.fa split.fa 2> self.log | gzip -1 > split.self.tmp.gz
    mv split.self.tmp.gz split.self.paf.gz ;;
  filt)
    [ -s filtered.self.paf.gz ] && return 0
    $E/python3 -I $P/scripts/37_filter_sat_paf.py satellite_regions.bed split.self.paf.gz filtered.tmp.paf.gz 2> filt.log
    mv filtered.tmp.paf.gz filtered.self.paf.gz; cat filt.log ;;
  purge)
    [ -s purged.fa ] && return 0
    $E/purge_dups -2 -T cutoffs -c PB.base.cov filtered.self.paf.gz > dups.bed 2> purge.log
    $E/get_seqs dups.bed $F > /dev/null 2> getseqs.log     # SEM -e (como no capixaba)
    seqkit stats -a purged.fa hap.fa $F | tee stats_purge.txt ;;
  busco)
    [ -s busco/purged_hym12/short_summary*.txt ] 2>/dev/null && return 0
    set +u; source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco; set -u
    mkdir -p busco && cd busco
    busco -i ../purged.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads -o purged_hym12 -f > busco.log 2>&1 ;;
  esac
}

# ---------------- gate de RAM + guard ----------------
stage() {   # stage <etapa> <MemAvailable mínima p/ iniciar, GB>
  local st=$1 need=$2 tries=0 lastlog=0 pid gpid rc grc av now
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $W/$st.out 2>&1 &
      pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/60_guard.log 2>&1 &
      gpid=$!
      rc=0; wait $pid || rc=$?
      grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      cat $W/$st.out
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 )); then
        tries=$((tries+1)); log "$st: morto pelo guard (RAM); tentativa $tries/$MAXTRY, aguardando"
        (( tries >= MAXTRY )) && { log "$st: desistindo"; return 1; }
        sleep 120
      else
        log "$st: ERRO real (rc=$rc), ver $W/$st.out"; return 1
      fi
    else
      now=$(date +%s)
      if (( now - lastlog > 1800 )); then log "$st: aguardando MemAvailable>=${need}GB (agora ${av}GB)"; lastlog=$now; fi
      sleep 60
    fi
  done
}

if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi

mkdir -p $W $EST
rm -f $EST/fim $EST/falhou
trap 's=$?; if [ $s -ne 0 ]; then log "FALHOU (saída $s)"; echo "$s" > $EST/falhou; fi' EXIT
stage rm 12 & p1=$!
stage map 25 & p2=$!
r=0; wait $p1 || r=1; wait $p2 || r=1
(( r == 0 )) || exit 1
stage cuts  12
stage self  21
stage filt  14
stage purge 16
stage busco 18
touch $EST/fim
log "60 ok"
