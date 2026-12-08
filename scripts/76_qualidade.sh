#!/bin/bash
# Métricas de qualidade da 75_final, com os mesmos programas e parâmetros de 71_qualidade.sh (69_final). Não altera a
# montagem e não apaga nada: saídas em 76_qualidade_75final/; uma saída parcial de tentativa anterior é renomeada.
#   trilha kmer:  Merqury (QV, completude, espectros) com os bancos meryl das leituras já contados em 71_qualidade/meryl
#                 (as leituras não mudaram) -> k-mers com limiares escolhidos à mão -> mapeamento do RNA-seq (HISAT2)
#   trilha map:   ONT contra a montagem (minimap2 map-ont) -> flagstat/stats/mosdepth -> CRAQ (erros estruturais)
#   trilha extra: gfastats, telômeros (tidk) e contatos Hi-C cis/trans (também na 69_final, como controle do método)
#   trilha tabelas: depois das outras; separa cobertura, erros de k-mers e eventos do CRAQ por classe
# Etapas com marca .ok são puladas; cada uma roda sob guard_mem.sh e é repetida se o guard a matar.
# Uso: setsid nohup bash scripts/76_qualidade.sh <kmer|map|extra|tabelas> > logs/76_<trilha>.log 2>&1 &
set -euo pipefail
P=$HOME/projetos/asf/seminigra; E=$HOME/bin/anaconda3/envs; W=$P/76_qualidade_75final; D=$P/75_final
ASM=$W/merrillae.fa
ONT=$P/02_trim/ont/ONT_porechop.q25.l1000.fq.gz
RNA=$P/02_trim/rna; MERYL=$P/71_qualidade/meryl
BIN_HIC=$P/65_hic_yahs/yahs.bin; CTG=$P/65_hic_yahs/contigs.fa.fai
MM=/opt/apps/minimap2/minimap2; HS=/opt/apps/GeneMark-ETP/tools
K=21; T=${T:-16}
GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-20}
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }
aparta() { if [ -e "$1" ]; then mv "$1" "$1.anterior_$(date +%s)"; fi; }
merqury_env() { set +u; source $HOME/bin/anaconda3/etc/profile.d/conda.sh; conda activate merqury; set -u
  export OMP_NUM_THREADS=$T; }

merq() {    # merq <ont|hic>
  merqury_env; local O=$W/merqury_$1
  aparta $O; mkdir -p $O; cd $O
  cp -r $MERYL/$1.k$K.meryl $1.meryl          # o Merqury grava o filtrado ao lado do banco
  $MERQURY/merqury.sh $1.meryl $ASM merrillae_$1
  [ -s merrillae_$1.qv ] && [ -s merrillae_$1.completeness.stats ]
}
qvsol() {   # qvsol <ont|hic> <limiar>...: completude e QV contra os k-mers com contagem > limiar
  merqury_env; local n=$1; shift; local O=$W/merqury_$n/solidos L S I E N
  aparta $O; mkdir -p $O; cd $O
  N=$(meryl statistics ../merrillae.meryl | awk 'NR==4{print $2}')
  printf 'limiar\tkmers_solidos\tsolidos_na_montagem\tcompletude_pct\tkmers_montagem_ausentes\tkmers_montagem\tQV\n' > resumo.tsv
  for L in "$@"; do
    meryl threads=$T greater-than $L output gt$L.meryl $MERYL/$n.k$K.meryl
    meryl threads=$T intersect output inter$L.meryl ../merrillae.meryl gt$L.meryl
    meryl threads=$T difference output aus$L.meryl ../merrillae.meryl gt$L.meryl
    S=$(meryl statistics gt$L.meryl | awk 'NR==3{print $2}')       # linha 3 = distintos
    I=$(meryl statistics inter$L.meryl | awk 'NR==3{print $2}')
    E=$(meryl statistics aus$L.meryl | awk 'NR==4{print $2}')      # linha 4 = ocorrências
    awk -v L=$L -v s=$S -v i=$I -v e=$E -v n=$N -v k=$K 'BEGIN{
      printf "%d\t%d\t%d\t%.4f\t%d\t%d\t%.4f\n", L, s, i, 100*i/s, e, n, -10*log(1-(1-e/n)^(1/k))/log(10)}' >> resumo.tsv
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
  mkdir -p $W/map; cd $W/map; local TMP=tmp_$$; mkdir $TMP
  $MM -ax map-ont -t $T -f 0.002 --secondary=no $ASM $ONT 2> minimap2.log \
    | $E/paqman/bin/samtools sort -@ 6 -m 2G -T $TMP/s -o ont.tmp.bam -
  mv ont.tmp.bam ont.bam; $E/paqman/bin/samtools index -@ 8 ont.bam
}
ontstat() {
  cd $W/map
  $E/paqman/bin/samtools flagstat -@ 8 ont.bam > flagstat.txt
  $E/paqman/bin/samtools stats -@ 8 ont.bam > stats.txt
  $E/paqman/bin/mosdepth -t 4 -n --by 10000 --thresholds 1,10,20,30 ont ont.bam
}
craq() {
  cd $W; aparta $W/craq     # o CRAQ falha com fasta que é link: liga o alvo, mas procura o nome do link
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
hiccis() {  # hiccis <69_final|75_final>
  mkdir -p $W/extra; cd $P/$1
  $E/yahs/bin/juicer pre $BIN_HIC juicer.agp $CTG 2> $W/extra/hic_juicer_$1.log \
    | $E/cooler/bin/python -I -B $P/scripts/76_hic_cis.py curado.agp > $W/extra/hic_cis_$1.txt
}
cobclasse() { $E/cooler/bin/python -I -B $P/scripts/76_estratifica.py cobertura > $W/extra/cobertura_por_classe.txt; }
errclasse() {  # errclasse <ont|hic>
  $E/cooler/bin/python -I -B $P/scripts/76_estratifica.py erros < $W/merqury_$1/merrillae_only.bed \
    > $W/extra/erros_por_classe_$1.txt; }
craqev() { $E/cooler/bin/python -I -B $P/scripts/76_craq_eventos.py > $W/extra/craq_eventos.txt; }
copias() {  # cópias na montagem por faixa de multiplicidade dos k-mers nas leituras ONT
  awk 'NR>1{c=$1; m=$2; v=$3; faixa = (m>=7&&m<=29)?"a_7-29(minoritários)":(m>=30&&m<=49)?"b_30-49":(m>=50&&m<=80)?"c_50-80(pico homozigoto)":(m>=81&&m<=200)?"d_81-200":(m>200)?"e_>200(repetidos)":""; if(faixa!=""){S[faixa"\t"c]+=v; T[faixa]+=v}} END{for(k in S){split(k,a,"\t"); printf "%s\t%s\t%d\t%.2f%%\n", a[1], a[2], S[k], 100*S[k]/T[a[1]]}}' \
    $W/merqury_ont/merrillae_ont.merrillae.spectra-cn.hist | sort -t"$(printf '\t')" -k1,1 -k2,2 > $W/extra/kmers_por_copia_ont.tsv
}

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
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/76_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; touch $W/estado/$st.ok; return 0; fi
      if (( grc == 1 || rc == 143 )); then tries=$((tries+1)); log "$st: morto pelo guard (RAM), tentativa $tries/$MAXTRY"; (( tries >= MAXTRY )) && return 1; sleep 120
      else log "$st: ERRO (rc=$rc), ver $W/estado/$st.out"; return 1; fi
    else sleep 60; fi
  done
}
if [ "${1:-}" = "__stage" ]; then shift; "$@"; exit 0; fi

mkdir -p $W; [ -e $ASM ] || ln -s $D/curado.fa $ASM 2>/dev/null || [ -e $ASM ]   # trilhas paralelas
falhas=0
case "${1:-}" in
  kmer)
    stage merqury_ont 30 merq ont || falhas=1
    stage merqury_hic 30 merq hic || falhas=1
    stage qvsol_ont 25 qvsol ont 6 30 || falhas=1
    stage qvsol_hic 25 qvsol hic 1 5 20 || falhas=1
    stage rna_idx 25 rna_idx && stage rna_map 20 rna_map || falhas=1 ;;
  map)
    stage ontbam 40 ontbam
    stage ontstat 15 ontstat
    stage craq 30 craq || falhas=1 ;;
  extra)
    stage gfastats 10 gfa || falhas=1
    stage telomeros 10 telo || falhas=1
    stage hic_cis_75 15 hiccis 75_final || falhas=1
    stage hic_cis_69 15 hiccis 69_final || falhas=1 ;;
  tabelas)
    stage cobertura_classe 10 cobclasse || falhas=1
    stage erros_ont 10 errclasse ont || falhas=1
    stage erros_hic 10 errclasse hic || falhas=1
    stage craq_eventos 10 craqev || falhas=1
    stage copias 5 copias || falhas=1 ;;
  *) sed -n 2,10p "$0"; exit 1 ;;
esac
(( falhas == 0 )) && log "76 $1 ok" || { log "76 $1 terminou com ERRO"; exit 1; }
