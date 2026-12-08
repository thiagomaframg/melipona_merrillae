#!/bin/bash
# Corta os adaptadores ONT das leituras Q25 (porechop 0.2.4 + 2ª passada) e remonta com o hifiasm, com os mesmos
# parâmetros da combinação C de 37_grade; depois compara os primários brutos. Aprovado pelo usuário em 2026-11-29.
# Não altera nada das montagens anteriores. Retomável: o que já está pronto é pulado.
# Uso: nohup setsid bash scripts/56_porechop_hifiasm.sh > logs/56_porechop_hifiasm.log 2>&1 &
# ATE=corte para parar depois do corte; IN, OUT, W, LINHAS, E permitem testar numa amostra.
set -euo pipefail
export SHELL=/bin/bash
export P=$HOME/projetos/asf/seminigra
IN=${IN:-$P/02_trim/ont/ONT_clean.q25.l1000.fq.gz}
OUT=${OUT:-$P/02_trim/ont/ONT_porechop.q25.l1000.fq.gz}
export W=${W:-$P/56_porechop}
M=$P/57_hifiasm_porechop/C_hc62_nhap6_s040
ANTIGA=$P/37_grade/C_hc62_nhap6_s040
LINHAS=${LINHAS:-1000000}          # 250 mil leituras por parte (limita a memória do porechop)
J=${J:-6}
export TP=${TP:-12}
export PORECHOP=$HOME/bin/anaconda3/envs/ont_trim/bin/porechop
E=${E:-$P/logs/56_estado}
mkdir -p "$E" "$W/partes" "$W/prontas" "$W/logs"
rm -f "$E/falhou" "$E/fim"
log() { echo "$(date '+%F %T') $*"; }
trap 's=$?; if [ $s -ne 0 ]; then log "FALHOU (saída $s)"; echo "$s" > "$E/falhou"; fi' EXIT

# 1) dividir em partes, na ordem original, deixando só o identificador no nome da leitura (as etiquetas do Dorado
#    são separadas por tabulação e o porechop poria o sufixo das leituras partidas no fim delas, repetindo o ID)
if [ ! -e "$W/partes.ok" ]; then
  log "dividindo $IN"
  rm -f "$W"/partes/p_*
  pigz -dc "$IN" | awk 'NR%4==1{sub(/[ \t].*/,"")} {print}' |
    split -l "$LINHAS" -d -a 3 --additional-suffix=.fastq --filter='pigz -p 4 -1 > $FILE.gz' - "$W/partes/p_"
  touch "$W/partes.ok"
fi
log "$(ls "$W"/partes/p_*.fastq.gz | wc -l) partes"

# 2) porechop (corta pontas e parte leituras com adaptador no meio) + segunda passada
corta() {
  local f=$1 n; n=$(basename "$f" .fastq.gz)
  [ -s "$W/prontas/$n.fastq.gz" ] && return 0
  "$PORECHOP" -i "$f" -t "$TP" 2> "$W/logs/$n.porechop.log" |
    python3 -I "$P/scripts/56_corta_restos.py" "$W/logs/$n.json" |
    pigz -p 4 > "$W/prontas/$n.tmp"
  mv "$W/prontas/$n.tmp" "$W/prontas/$n.fastq.gz"
  echo "$(date '+%F %T') parte pronta: $n"
}
export -f corta
log "porechop: $J partes por vez, $TP threads cada"
parallel -j "$J" --halt now,fail=1 'set -eo pipefail; corta {}' ::: "$W"/partes/p_*.fastq.gz

# 3) juntar na ordem e conferir
if [ ! -s "$OUT" ]; then
  cat "$W"/prontas/p_*.fastq.gz > "$OUT.tmp"
  mv "$OUT.tmp" "$OUT"
fi
python3 -I - "$W" <<'EOF'
import collections, glob, json, re, sys
W = sys.argv[1]
t = collections.Counter()
for f in glob.glob(W + '/logs/p_*.json'):
    t.update(json.load(open(f)))
pc = collections.Counter()
for f in glob.glob(W + '/logs/p_*.porechop.log'):
    x = re.sub(r'\x1b\[[0-9;]*m', '', open(f, errors='replace').read())
    for chave, padrao in (('lidas', r'([\d,]+) reads loaded'),
                          ('cortadas_no_inicio', r'([\d,]+) / [\d,]+ reads had adapters trimmed from their start'),
                          ('cortadas_no_fim', r'([\d,]+) / [\d,]+ reads had adapters trimmed from their end'),
                          ('partidas_no_meio', r'([\d,]+) / [\d,]+ reads were split')):
        m = re.search(padrao, x)
        if m:
            pc[chave] += int(m.group(1).replace(',', ''))
with open(W + '/resumo_corte.tsv', 'w') as o:
    for origem, c in (('porechop', pc), ('segunda_passada', t)):
        for k, v in c.items():
            o.write(f'{origem}\t{k}\t{v}\n')
print(open(W + '/resumo_corte.tsv').read())
EOF
seqkit stats -a -T -j 8 "$IN" "$OUT" | tee "$W/seqkit_stats.tsv"
# trava: o corte não pode ter perdido dados (pb de saída entre 97% e 100% da entrada)
awk -F'\t' 'NR==2{a=$5} NR==3{b=$5} END{r=b/a; printf "pb saída/entrada: %.4f\n", r; exit !(r>0.97 && r<=1)}' "$W/seqkit_stats.tsv"
log "corte concluído: $OUT"
if [ "${ATE:-}" = corte ]; then log "fim (ATE=corte)"; touch "$E/fim"; exit 0; fi

# 4) hifiasm com os parâmetros da C; pasta nova, correção e sobreposições calculadas do zero
mkdir -p "$M" && cd "$M"
if [ ! -s ont_q25.bp.p_ctg.fa ]; then
  log "hifiasm"
  hifiasm --ont -t 48 -l 3 --hom-cov 62 --n-hap 6 -s 0.4 -o ont_q25 "$OUT" > hifiasm.log 2>&1
  for g in ont_q25.bp.hap1.p_ctg ont_q25.bp.hap2.p_ctg ont_q25.bp.p_ctg; do
    awk '/^S/{print ">"$2"\n"$3}' $g.gfa > $g.fa.tmp && mv $g.fa.tmp $g.fa
  done
fi
log "hifiasm concluído"

# 5) BUSCO do primário (mesmo comando da grade)
if [ ! -s busco/short_summary.specific.hymenoptera_odb12.p_ctg.txt ]; then
  log "BUSCO"
  ( set +u; source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate busco; mkdir -p busco && cd busco
    busco -i ../ont_q25.bp.p_ctg.fa -l hymenoptera_odb12 -m genome -c 24 --offline \
      --download_path /data/busco_downloads -o p_ctg -f > busco.log 2>&1 )
  cp busco/p_ctg/short_summary.specific.hymenoptera_odb12.p_ctg.txt busco/
fi

# 6) FCS-adaptor nos dois primários brutos
A=$P/53_triagem_contaminantes/adaptador
for par in "antiga:$ANTIGA" "nova:$M"; do
  S=$P/57_hifiasm_porechop/fcs/${par%%:*}
  [ -s "$S/fcs_adaptor_report.txt" ] && continue
  log "FCS-adaptor: ${par%%:*}"
  mkdir -p "$S"
  bash "$A/run_fcsadaptor.sh" --fasta-input "${par#*:}/ont_q25.bp.p_ctg.fa" --output-dir "$S" --euk \
    --container-engine singularity --image "$A/fcs-adaptor.sif" > "$S/execucao.log" 2>&1
done

# 7) tabela comparativa
python3 -I "$P/scripts/57_compara.py" "$ANTIGA" "$M" "$P/57_hifiasm_porechop"
log "fim"
touch "$E/fim"
