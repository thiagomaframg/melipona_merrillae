#!/bin/bash
# purge_dups COM filtro de satélite (receita de capixaba, purge_dups_run_v2) + BUSCO hymenoptera_odb12
# no primário de TODAS as corridas da grade do hifiasm (37_grade/<corrida>/ont_q25.bp.p_ctg.fa). Um genoma por vez.
# Derivado de 37_purge_sat_homcov62.sh (mesmas etapas e mesmos parâmetros). Cada corrida só entra quando a grade (37_grade_hifiasm.sh)
# já escreveu sua linha em 37_grade/resumo.tsv (hifiasm + BUSCO prontos).
# Etapas por genoma: rm (RepeatMasker c/ Sat196_seminigra -> satellite_regions.bed) -> map (reads x asm) -> cuts (pbcstat/calcuts)
#   -> self (split_fa + minimap2 -x asm5, sem -DP/-f) -> filt (37_filter_sat_paf.py) -> purge (purge_dups -2 + get_seqs SEM -e) -> busco
# Cada etapa só começa com MemAvailable >= necessidade (espera) e roda sob guard_mem.sh (limite GUARD_MIN GB);
# se o guard matar a etapa, espera e repete (as etapas são idempotentes; saídas gravadas via .tmp + mv).
# Uso: setsid nohup bash 38_purge_sat_grade.sh > logs/38_purge_sat_grade.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra
E=~/bin/anaconda3/envs/purge_dups_env/bin
MM=/opt/apps/minimap2/minimap2
T=${T:-12}
PA=${PA:-3}                 # RepeatMasker: -pa N usa ~4N threads com rmblastn (3 -> ~12)
GUARD_MIN=${GUARD_MIN:-9}
MAXTRY=${MAXTRY:-30}
READS=$P/02_trim/ont/ONT_clean.q25.l1000.fa.gz
LIB=$P/36_satelite/Sat196_seminigra.fasta
W=$P/38_purge_sat_grade
SELF=$(readlink -f "$0")
GENOMES=${GENOMES:-"A_hc62_nhap6 B_hc62_s040 C_hc62_nhap6_s040 D_hc100_nhap6"}
export PATH=/data/RepeatMasker:/usr/local/bin:$PATH

fa_of() { echo $P/37_grade/$1/ont_q25.bp.p_ctg.fa; }
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }

# ---------------- etapas (rodam em subprocesso: $0 __stage <etapa> <genoma>) ----------------
run_stage() {
  local st=$1 N=$2 F; F=$(fa_of $N)
  mkdir -p $W/$N; cd $W/$N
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
    /home/thiagomafra/bin/anaconda3/envs/purge_dups_env/bin/python3 -I $P/scripts/37_filter_sat_paf.py satellite_regions.bed split.self.paf.gz filtered.tmp.paf.gz 2> filt.log
    mv filtered.tmp.paf.gz filtered.self.paf.gz; cat filt.log ;;
  purge)
    [ -s purged.fa ] && return 0
    $E/purge_dups -2 -T cutoffs -c PB.base.cov filtered.self.paf.gz > dups.bed 2> purge.log
    $E/get_seqs dups.bed $F > /dev/null 2> getseqs.log     # SEM -e (como no capixaba)
    seqkit stats -a purged.fa hap.fa $F | tee stats_purge.txt ;;
  busco)
    [ -s busco/purged_hym12/short_summary*.txt ] 2>/dev/null && return 0
    source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco
    mkdir -p busco && cd busco
    busco -i ../purged.fa -l hymenoptera_odb12 -m genome -c $T --offline --download_path /data/busco_downloads -o purged_hym12 -f > busco.log 2>&1 ;;
  esac
}

# ---------------- gate de RAM + guard ----------------
stage() {   # stage <etapa> <genoma> <MemAvailable mínima p/ iniciar, GB>
  local st=$1 N=$2 need=$3 tries=0 lastlog=0 pid gpid rc grc
  while :; do
    local av; av=$(avail)
    if (( av >= need )); then
      log "[$N] $st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st $N > $W/$N/$st.out 2>&1 &
      pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/38_guard.log 2>&1 &
      gpid=$!
      rc=0; wait $pid || rc=$?
      grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      cat $W/$N/$st.out
      if (( rc == 0 )); then log "[$N] $st: ok"; return 0; fi
      if (( grc == 1 )); then
        tries=$((tries+1)); log "[$N] $st: morto pelo guard (RAM); tentativa $tries/$MAXTRY, aguardando"
        (( tries >= MAXTRY )) && { log "[$N] $st: desistindo"; return 1; }
        sleep 120
      else
        log "[$N] $st: ERRO real (rc=$rc), ver $W/$N/$st.out"; return 1
      fi
    else
      local now; now=$(date +%s)
      if (( now - lastlog > 1800 )); then log "[$N] $st: aguardando MemAvailable>=${need}GB (agora ${av}GB)"; lastlog=$now; fi
      sleep 60
    fi
  done
}

if [ "${1:-}" = "__stage" ]; then run_stage $2 $3; exit 0; fi

mkdir -p $W $P/logs
for N in $GENOMES; do
  mkdir -p $W/$N
  until awk -F'\t' -v n=$N '$1==n{f=1} END{exit !f}' $P/37_grade/resumo.tsv 2>/dev/null; do
    log "[$N] aguardando a grade terminar hifiasm+BUSCO desta corrida"; sleep 300
  done
  stage rm    $N 12
  stage map   $N 25
  stage cuts  $N 12
  stage self  $N 21
  stage filt  $N 14
  stage purge $N 16
  stage busco $N 18
  log "[$N] concluído"
done
log "purge_sat grade ok"
