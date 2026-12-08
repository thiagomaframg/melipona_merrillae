#!/bin/bash
# Triagem local de contaminantes na montagem de M. merrillae (51_montagem_quebrada). Não altera a montagem:
# gera tabelas de candidatos para decisão manual.
# Uso:  bash scripts/53_triagem_contaminantes.sh <etapa>
# Ordem: 1) adaptador (baixa 2 arquivos do NCBI); conferir o relatório; 2) tudo.
#   adaptador | bancos | janelas | cobertura | blastn | resumo | blastx
#   tudo = janelas cobertura blastn resumo blastx resumo
# Etapas com saída pronta são puladas. blastn e blastx só rodam se o banco passar na conferência de "bancos".
set -euo pipefail

P=$HOME/projetos/asf/seminigra
W=$P/53_triagem_contaminantes
ASM=$P/51_montagem_quebrada/scaffolds.fa
MASK=$P/51_montagem_quebrada/repeticoes/Mmer_scaffolds.softmask.fasta
READS=$P/02_trim/ont/ONT_clean.q25.l1000.fa.gz
# bancos: pastas novas criadas por 54_atualiza_bancos.sh (as variáveis NT e NR têm prioridade)
ultimo() { ls -d /data/databases/"$1"_20??-??-?? 2>/dev/null | tail -1 || true; }
NT=${NT:-$(ultimo core_nt)/core_nt}
NR=${NR:-$(ultimo clustered_nr)/clustered_nr}
BLASTBIN=${BLASTBIN:-$HOME/bin/anaconda3/envs/busco/bin}   # BLAST+ 2.17 (o do sistema é 2.12)
MM=/opt/apps/minimap2/minimap2
PY="python3 -I $P/scripts/53_triagem_resumo.py"
T=${T:-32}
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

blastn_nt() {      # nucleotídeo contra core_nt (parâmetros no estilo do BlobToolKit)
  [ -s "$W/blastn_core_nt.tsv" ] && return 0
  confere "$NT" njs
  "$BLASTBIN/blastn" -task megablast -db "$NT" -query "$W/janelas.fa" -outfmt "$FMT" \
    -evalue 1e-25 -max_target_seqs 10 -max_hsps 3 -num_threads "$T" -mt_mode 1 \
    -out "$W/blastn_core_nt.tsv.tmp"
  mv "$W/blastn_core_nt.tsv.tmp" "$W/blastn_core_nt.tsv"
}

resumo() {         # tabela por scaffold, gráfico GC x cobertura e candidatos.fa
  $PY resumo "$ASM" "$MASK" "$W"
}

blastx_nr() {      # proteína, só nas janelas candidatas
  [ -s "$W/blastx_nr.tsv" ] && return 0
  [ -s "$W/candidatos.fa" ] || { log "sem candidatos.fa (ou vazio): blastx não é necessário"; return 0; }
  confere "$NR" pjs
  "$BLASTBIN/blastx" -task blastx-fast -db "$NR" -query "$W/candidatos.fa" -outfmt "$FMT" \
    -evalue 1e-10 -max_target_seqs 10 -max_hsps 3 -num_threads "$T" -mt_mode 1 \
    -out "$W/blastx_nr.tsv.tmp"
  mv "$W/blastx_nr.tsv.tmp" "$W/blastx_nr.tsv"
}

adaptador() {      # FCS-adaptor do NCBI (baixa o script e a imagem; roda localmente)
  local A=$W/adaptador
  mkdir -p "$A/saida"
  cd "$A"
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
  *) sed -n 2,8p "$0"; exit 1 ;;
esac
