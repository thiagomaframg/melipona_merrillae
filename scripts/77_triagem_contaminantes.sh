#!/bin/bash
# Cópia de 70_triagem_contaminantes.sh para a 75_final (01/12/2026, a pedido do usuário). Mesmos programas, parâmetros,
# bancos (core_nt 2026-11-21, clustered_nr 2026-11-20) e taxdump; mudam só a montagem, a máscara e a pasta de saída.
# Não altera a montagem: gera tabelas de candidatos para decisão manual.
# Uso:  bash scripts/70_triagem_contaminantes.sh <etapa>
# Ordem: 1) adaptador (usa o FCS-adaptor já baixado em 53_); conferir o relatório; 2) tudo.
#   adaptador | bancos | janelas | cobertura | blastn | resumo | blastx
#   tudo = janelas cobertura blastn resumo blastx resumo
# Etapas com saída pronta são puladas. blastn e blastx só rodam se o banco passar na conferência de "bancos".
set -euo pipefail

P=$HOME/projetos/asf/seminigra
W=$P/77_triagem_contaminantes
ASM=$P/75_final/curado.fa
MASK=$P/75_final/repeticoes/Mmer_scaffolds.softmask.fasta
READS=$P/02_trim/ont/ONT_porechop.q25.l1000.fq.gz
export TAXDUMP=${TAXDUMP:-$P/53_triagem_contaminantes/taxdump}
# bancos: pastas novas criadas por 54_atualiza_bancos.sh (as variáveis NT e NR têm prioridade)
ultimo() { ls -d /data/databases/"$1"_20??-??-?? 2>/dev/null | tail -1 || true; }
NT=${NT:-$(ultimo core_nt)/core_nt}
NR=${NR:-$(ultimo clustered_nr)/clustered_nr}
BLASTBIN=${BLASTBIN:-$HOME/bin/anaconda3/envs/busco/bin}   # BLAST+ 2.17 (o do sistema é 2.12)
MM=/opt/apps/minimap2/minimap2
PY="python3 -I $P/scripts/53_triagem_resumo.py"
T=${T:-32}
NB=6                   # blocos do blastn (um bloco pronto não é refeito)
TB=${TB:-48}           # threads do blastn e do blastx
FMT='6 qseqid sacc staxids pident length qstart qend evalue bitscore'

mkdir -p "$W"
log() { echo "$(date '+%F %T') $*"; }

confere() {        # confere <banco> <njs|pjs>: sequências nos metadados = sequências que o BLAST lê
  local info meta lido
  info=$("$BLASTBIN/blastdbcmd" -db "$1" -info) || return 1
  meta=$(grep -oP '"number-of-sequences": *\K[0-9]+' "$1.$2")
  lido=$(grep -oP '[0-9,]+(?= sequences)' <<< "$info" | head -1 | tr -d ,)
  { echo "== $1 ($(date +%F))"; sed -n '1,/Volumes:/p' <<< "$info"; echo "metadados: $meta sequências"; } >> "$W/bancos_usados.txt"
  [ "$meta" = "$lido" ] && { log "banco consistente: $1 ($lido sequências; $(grep -oP 'Date: \K[A-Za-z]+ [0-9]+, [0-9]+' <<< "$info"))"; return 0; }
  log "BANCO INCONSISTENTE: $1 (metadados $meta, leitura $lido sequências)"; return 1
}

bancos() { local r=0; confere "$NT" njs || r=1; confere "$NR" pjs || r=1; return $r; }

janelas() {        # repetições (minúsculas) viram N; janelas de 10 kb com >= 1 kb sem máscara
  [ -s "$W/janelas.fa" ] && return 0
  $PY janelas "$MASK" "$W"
}

cobertura() {      # leituras ONT Q25 contra os scaffolds (mesmos -x e -f usados antes no projeto)
  [ -s "$W/reads.paf.gz" ] && return 0
  "$MM" -x map-ont -t "$T" -f 0.002 --secondary=no "$ASM" "$READS" 2> "$W/minimap2.log" | gzip -1 > "$W/reads.paf.gz.tmp"
  mv "$W/reads.paf.gz.tmp" "$W/reads.paf.gz"
}

blastn_nt() {      # nucleotídeo contra core_nt (parâmetros no estilo do BlobToolKit), bloco a bloco
  [ -s "$W/blastn_core_nt.tsv" ] && return 0
  confere "$NT" njs
  local B=$W/blastn_blocos q o
  if [ ! -e "$B/split.ok" ]; then
    mkdir -p "$B"
    seqkit split2 -p $NB -f -O "$B/q" "$W/janelas.fa" 2> "$B/split.log"
    touch "$B/split.ok"
  fi
  for q in "$B"/q/*.fa; do
    o=${q%.fa}.tsv
    [ -e "$o" ] && continue
    log "blastn: $(basename "$q")"
    # cada bloco (~36 Mb sem máscara) é resolvido em UMA leitura do core_nt: o padrão do megablast (5 Mb) relê o banco a
    # cada pedaço, e com -mt_mode 1 um bloco de 6 Mb usava só 2 threads (mesmos valores do blastn da capixaba)
    BATCH_SIZE=100000000 CHUNK_SIZE=100000000 "$BLASTBIN/blastn" -task megablast -db "$NT" -query "$q" -outfmt "$FMT" \
      -evalue 1e-25 -max_target_seqs 10 -max_hsps 3 -num_threads "$TB" \
      -out "$o.tmp"
    mv "$o.tmp" "$o"
  done
  [ "$(ls "$B"/q/*.fa | wc -l)" = "$(ls "$B"/q/*.tsv | wc -l)" ]
  cat "$B"/q/*.tsv > "$W/blastn_core_nt.tsv.tmp"
  mv "$W/blastn_core_nt.tsv.tmp" "$W/blastn_core_nt.tsv"
}

resumo() {         # tabela por scaffold, gráfico GC x cobertura e candidatos.fa
  $PY resumo "$ASM" "$MASK" "$W"
}

blastx_nr() {      # proteína, só nas janelas candidatas
  [ -s "$W/blastx_nr.tsv" ] && return 0
  [ -s "$W/candidatos.fa" ] || { log "sem candidatos.fa (ou vazio): blastx não é necessário"; return 0; }
  confere "$NR" pjs
  # um lote com todos os candidatos: o banco é lido uma vez e dividido entre as threads (com -mt_mode 1 usava 4)
  # CHUNK_SIZE precisa ser múltiplo de 3 em busca traduzida
  BATCH_SIZE=100002 CHUNK_SIZE=100002 "$BLASTBIN/blastx" -task blastx-fast -db "$NR" -query "$W/candidatos.fa" -outfmt "$FMT" \
    -evalue 1e-10 -max_target_seqs 10 -max_hsps 3 -num_threads "$TB" \
    -out "$W/blastx_nr.tsv.tmp"
  mv "$W/blastx_nr.tsv.tmp" "$W/blastx_nr.tsv"
}

adaptador() {      # FCS-adaptor do NCBI (baixa o script e a imagem; roda localmente)
  local A=$W/adaptador
  mkdir -p "$A/saida"
  cd "$A"
  local ANT=$P/70_triagem_contaminantes/adaptador
  [ -s run_fcsadaptor.sh ] || [ ! -s $ANT/run_fcsadaptor.sh ] || cp $ANT/run_fcsadaptor.sh .
  [ -s fcs-adaptor.sif ] || [ ! -s $ANT/fcs-adaptor.sif ] || cp $ANT/fcs-adaptor.sif .
  [ -s run_fcsadaptor.sh ] || curl -fLO https://github.com/ncbi/fcs/raw/main/dist/run_fcsadaptor.sh
  [ -s fcs-adaptor.sif ] || { curl -fL https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/releases/latest/fcs-adaptor.sif \
                              -o fcs-adaptor.sif.tmp && mv fcs-adaptor.sif.tmp fcs-adaptor.sif; }
  sha256sum run_fcsadaptor.sh fcs-adaptor.sif > versoes.sha256
  bash run_fcsadaptor.sh --fasta-input "$ASM" --output-dir "$A/saida" --euk \
    --container-engine singularity --image "$A/fcs-adaptor.sif"
  column -t -s $'\t' saida/fcs_adaptor_report.txt
}

run() { log "início: $1"; "$1"; log "fim: $1"; }

case "${1:-}" in
  janelas|cobertura|resumo|adaptador|bancos) run "$1" ;;
  blastn) run blastn_nt ;;
  blastx) run blastx_nr ;;
  tudo) for e in janelas cobertura blastn_nt resumo blastx_nr resumo; do run "$e"; done ;;
  *) sed -n 2,9p "$0"; exit 1 ;;
esac
