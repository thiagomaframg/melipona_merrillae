#!/bin/bash
# Versão retomável do 65_hic_yahs.sh: o mapeamento em um só passo foi morto 7 vezes pelo guard (RAM tomada por outros
# trabalhos) e recomeçava do zero. Os pares são divididos em blocos; cada bloco é mapeado com os mesmos parâmetros
# (bwa-mem2 mem -5SP, sem pareamento, logo o resultado não depende da divisão) e guardado. Depois: samtools cat ->
# samblaster -> samtools view -F 3340 (os mesmos filtros), YaHS --no-contig-ec e juicer pre. Reaproveita o índice de
# 65_hic_yahs. Cada etapa só começa com RAM livre e roda sob guard_mem.sh; morta, é repetida.
# Uso: setsid nohup bash scripts/66_hic_blocos.sh > logs/66_hic.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra; E=~/bin/anaconda3/envs
export PATH=$E/yahs/bin:/opt/apps/bwa-mem2/bwa-mem2-2.2.1_x64-linux:$PATH
T=${T:-16}; N=${N:-40}; GUARD_MIN=${GUARD_MIN:-9}; MAXTRY=${MAXTRY:-200}
R1=$P/02_trim/hic/003H0001_1.trim.fq.gz; R2=$P/02_trim/hic/003H0001_2.trim.fq.gz
D=$P/65_hic_yahs; B=$D/blocos; EST=$P/logs/66_estado
SELF=$(readlink -f "$0")
avail() { awk '/MemAvailable/{printf "%d",$2/1048576}' /proc/meminfo; }
log() { echo "$(date '+%F %T') $*"; }

run_stage() {
  cd $D
  [ -s index.ok ] || { echo "índice ausente"; exit 2; }
  case $1 in
  split) [ -s split.ok ] && return 0
         rm -rf $B; seqkit split2 -1 $R1 -2 $R2 -p $N -O $B -f -j 4 2> split.log
         [ "$(ls $B/*_1.trim.part_*.fq.gz | wc -l)" = $N ] && [ "$(ls $B/*_2.trim.part_*.fq.gz | wc -l)" = $N ]
         echo ok > split.ok ;;
  map_*) local i=${1#map_} a b
         [ -s $B/map_$i.bam ] && return 0
         a=$(ls $B/*_1.trim.part_$i.fq.gz); b=$(ls $B/*_2.trim.part_$i.fq.gz)
         bwa-mem2 mem -5SP -t $T contigs.fa $a $b 2> $B/bwa_$i.log | samtools view -@ 2 -b -o $B/map_$i.tmp.bam -
         samtools quickcheck $B/map_$i.tmp.bam
         mv $B/map_$i.tmp.bam $B/map_$i.bam ;;
  merge) [ -s hic.bam ] && return 0
         [ "$(ls $B/map_[0-9]*.bam | grep -vc tmp)" = $N ]
         samtools cat -o /dev/stdout $(ls $B/map_[0-9]*.bam | sort) | samtools view -@ 2 -h - \
           | samblaster 2> samblaster.log | samtools view -@ 4 -S -h -b -F 3340 -o hic.tmp.bam -
         samtools quickcheck hic.tmp.bam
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
  local st=$1 need=$2 tries=0 lastlog=0 pid gpid rc grc av now
  while :; do
    av=$(avail)
    if (( av >= need )); then
      log "$st: iniciando (MemAvailable=${av}GB, tentativa $((tries+1)))"
      setsid bash "$SELF" __stage $st > $D/etapa.out 2>&1 & pid=$!
      bash $P/scripts/guard_mem.sh $pid $GUARD_MIN >> $P/logs/66_guard.log 2>&1 & gpid=$!
      rc=0; wait $pid || rc=$?; grc=0
      if kill -0 $gpid 2>/dev/null; then kill $gpid 2>/dev/null || true; else wait $gpid || grc=$?; fi
      if (( rc == 0 )); then log "$st: ok"; return 0; fi
      if (( grc == 1 || rc == 143 || rc == 137 )); then
        tries=$((tries+1)); log "$st: morto (RAM; rc=$rc), tentativa $tries/$MAXTRY"
        (( tries >= MAXTRY )) && return 1
        sleep 120
      else log "$st: ERRO (rc=$rc)"; cat $D/etapa.out; return 1; fi
    else
      now=$(date +%s)
      if (( now - lastlog > 1800 )); then log "$st: aguardando MemAvailable>=${need}GB (agora ${av}GB)"; lastlog=$now; fi
      sleep 60
    fi
  done
}
if [ "${1:-}" = "__stage" ]; then run_stage $2; exit 0; fi
mkdir -p $EST
rm -f $EST/fim $EST/falhou
trap 's=$?; if [ $s -ne 0 ]; then log "FALHOU (saída $s)"; echo "$s" > $EST/falhou; fi' EXIT
stage split 20
for i in $(seq -f '%03g' 1 $N); do
  [ -s $B/map_$i.bam ] || stage map_$i 32
done
stage merge 20
stage yahs  20
stage pre   25
cat $D/stats_scaffolds.txt
grep -E 'Pair Type|Both Mapped|Total' $D/samblaster.log
touch $EST/fim
log "66 ok"
