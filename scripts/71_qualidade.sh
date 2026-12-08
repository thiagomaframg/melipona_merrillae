#!/bin/bash
# Métricas de qualidade da montagem final (69_final/curado.fa). Não altera a montagem. Saídas em 71_qualidade/.
#   trilha kmer:  contagem meryl (k=21) das leituras ONT (porechop, Q25; as mesmas da montagem) e do Hi-C
#                 (Illumina, outro indivíduo) -> Merqury (QV, completude, espectros)
#                 -> mapeamento do RNA-seq (HISAT2)
#   trilha map:   ONT contra a montagem (minimap2 map-ont) -> flagstat/stats/mosdepth -> CRAQ (erros estruturais)
#   trilha extra: gfastats, telômeros (tidk) e contatos Hi-C cis/trans
#   trilha solidos: completude e QV com limiares de contagem escolhidos à mão
# Etapas com marca .ok são puladas; cada uma roda sob guard_mem.sh e é repetida se o guard a matar.
# Uso: setsid nohup bash scripts/71_qualidade.sh <kmer|map|extra|solidos> > logs/71_<trilha>.log 2>&1 &
set -euo pipefail
P=$HOME/projetos/asf/seminigra; E=$HOME/bin/anaconda3/envs; W=$P/71_qualidade
ASM=$W/merrillae.fa
ONT=$P/02_trim/ont/ONT_porechop.q25.l1000.fq.gz
HIC1=$P/02_trim/hic/003H0001_1.trim.fq.gz; HIC2=$P/02_trim/hic/003H0001_2.trim.fq.gz
RNA=$P/02_trim/rna
MM=/opt/apps/minimap2/minimap2; HS=/opt/apps/GeneMark-ETP/tools
K=21; T=${T:-16}; MEM=${MEM:-32}
GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-20}
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
merqury_env() { set +u; source $HOME/bin/anaconda3/etc/profile.d/conda.sh; conda activate merqury; set -u
  export OMP_NUM_THREADS=$T; }

conta() {   # conta <nome> <arquivos...>
  local n=$1; shift
  merqury_env; mkdir -p $W/meryl; cd $W/meryl
  rm -rf $n.k$K.tmp.meryl
  meryl count k=$K threads=$T memory=$MEM "$@" output $n.k$K.tmp.meryl
  rm -rf $n.k$K.meryl; mv $n.k$K.tmp.meryl $n.k$K.meryl
}
merq() {    # merq <ont|hic>
  merqury_env; local D=$W/merqury_$1
  rm -rf $D; mkdir -p $D; cd $D
  cp -r $W/meryl/$1.k$K.meryl $1.meryl          # o Merqury grava o filtrado ao lado do banco
  $MERQURY/merqury.sh $1.meryl $ASM merrillae_$1
  [ -s merrillae_$1.qv ] && [ -s merrillae_$1.completeness.stats ]
}
qvsol() {   # qvsol <ont|hic> <limiar>...: completude e QV contra os k-mers com contagem > limiar (cada limiar dado à mão:
            # o Merqury apaga o banco filtrado dele e, no Hi-C, escolhe limiar 409 porque não há pico no histograma)
  merqury_env; local n=$1; shift; local D=$W/merqury_$n/solidos L S I E N
  rm -rf $D; mkdir -p $D; cd $D
  N=$(meryl statistics ../merrillae.meryl | awk 'NR==4{print $2}')
  printf 'limiar\tkmers_solidos\tsolidos_na_montagem\tcompletude_pct\tkmers_montagem_ausentes\tkmers_montagem\tQV\n' > resumo.tsv
  for L in "$@"; do
    meryl threads=$T greater-than $L output gt$L.meryl ../$n.meryl
    meryl threads=$T intersect output inter$L.meryl ../merrillae.meryl gt$L.meryl
    meryl threads=$T difference output aus$L.meryl ../merrillae.meryl gt$L.meryl
    S=$(meryl statistics gt$L.meryl | awk 'NR==3{print $2}')       # linha 3 = distintos
    I=$(meryl statistics inter$L.meryl | awk 'NR==3{print $2}')
    E=$(meryl statistics aus$L.meryl | awk 'NR==4{print $2}')      # linha 4 = ocorrências
    awk -v L=$L -v s=$S -v i=$I -v e=$E -v n=$N -v k=$K 'BEGIN{
      printf "%d\t%d\t%d\t%.4f\t%d\t%d\t%.4f\n", L, s, i, 100*i/s, e, n, -10*log(1-(1-e/n)^(1/k))/log(10)}' >> resumo.tsv
    rm -rf gt$L.meryl inter$L.meryl aus$L.meryl
  done
  cat resumo.tsv
}
rna_idx() {
  mkdir -p $W/rna; cd $W/rna
  $HS/hisat2-build -p $T $ASM idx > build.log 2>&1
}
rna_map() {
  cd $W/rna
  for s in 002T0001 002T0002 002T0003; do
    [ -s $s.ok ] && continue
    $HS/hisat2 -p $T -x idx -1 $RNA/${s}_1.trim.fq.gz -2 $RNA/${s}_2.trim.fq.gz --summary-file $s.summary.txt \
      -S /dev/null 2> $s.log
    echo ok > $s.ok
  done
}
ontbam() {
  mkdir -p $W/map; cd $W/map; rm -rf tmp; mkdir tmp
  $MM -ax map-ont -t $T -f 0.002 --secondary=no $ASM $ONT 2> minimap2.log \
    | $E/paqman/bin/samtools sort -@ 6 -m 2G -T tmp/s -o ont.tmp.bam -
  mv ont.tmp.bam ont.bam; $E/paqman/bin/samtools index -@ 8 ont.bam; rm -rf tmp
}
ontstat() {
  cd $W/map
  $E/paqman/bin/samtools flagstat -@ 8 ont.bam > flagstat.txt
  $E/paqman/bin/samtools stats -@ 8 ont.bam > stats.txt
  $E/paqman/bin/mosdepth -t 4 -n --by 10000 --thresholds 1,10,20,30 ont ont.bam
}
craq() {
  cd $W; rm -rf craq     # o CRAQ falha com fasta que é link: liga o alvo, mas procura o nome do link
  local cov; cov=$(awk '$1=="total"{printf "%.0f", $4}' map/ont.mosdepth.summary.txt)
  PATH=$E/paqman/bin:$PATH $E/paqman/bin/craq -g $(readlink -f $ASM) -sms $W/map/ont.bam -x map-ont -avgl $cov -t $T -D $W/craq > craq.log 2>&1
  ls $W/craq/runAQI_out/*Report > /dev/null
}
gfa() { mkdir -p $W/extra; $E/redundans_env/bin/gfastats $ASM --threads 4 > $W/extra/gfastats.txt; }
telo() {
  mkdir -p $W/extra; cd $W/extra
  $E/tidk/bin/tidk search --string TTAGG --window 10000 --output merrillae --dir tidk $ASM > tidk.log 2>&1
  python3 -I -B $P/scripts/71_telomeros.py $ASM > telomeros.txt
}
hiccis() { mkdir -p $W/extra; $E/cooler/bin/python -I -B $P/scripts/71_hic_cis.py $P/69_final > $W/extra/hic_cis.txt; }

stage() {  # stage <nome> <MemAvailable mínima p/ iniciar> <função> [args]
  local st=$1 need=$2; shift 2
  local tries=0 pid gpid rc grc av
  mkdir -p $W/estado
  [ -e $W/estado/$st.ok ] && return 0
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage "$@" > $W/estado/$st.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/71_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; touch $W/estado/$st.ok; return 0; fi
      if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && return 1; sleep 120
      else log "$st: ERRO (rc=$rc), ver $W/estado/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then shift; "$@"; exit 0; fi

mkdir -p $W; [ -e $ASM ] || ln -s $P/69_final/curado.fa $ASM 2>/dev/null || [ -e $ASM ]   # trilhas paralelas
falhas=0
case "${1:-}" in
  kmer)
    stage meryl_ont 45 conta ont $ONT
    stage meryl_hic 45 conta hic $HIC1 $HIC2
    stage merqury_ont 30 merq ont || falhas=1
    stage merqury_hic 30 merq hic || falhas=1
    stage rna_idx 25 rna_idx && stage rna_map 20 rna_map || falhas=1 ;;
  solidos)   # depois da trilha kmer ter passado por merqury_ont e merqury_hic. 30 = vale antes do pico homozigoto ONT
    stage qvsol_ont 25 qvsol ont 6 30 || falhas=1
    stage qvsol_hic 25 qvsol hic 1 5 20 || falhas=1 ;;
  map)
    stage ontbam 40 ontbam
    stage ontstat 15 ontstat
    stage craq 30 craq || falhas=1 ;;
  extra)
    stage gfastats 10 gfa || falhas=1
    stage telomeros 10 telo || falhas=1
    stage hic_cis 20 hiccis || falhas=1 ;;
  *) sed -n 2,10p "$0"; exit 1 ;;
esac
(( falhas == 0 )) && log "71 $1 ok" || { log "71 $1 terminou com ERRO"; exit 1; }
