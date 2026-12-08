#!/bin/bash
# Conferência extra da triagem: blastn SEM máscara dos scaffolds de GC > 43% ou cobertura ONT > 150x (na anotação:
# rDNA e elementos associados), que na triagem principal ficaram quase todos como N. Mesmos parâmetros do blastn de
# 77_triagem_contaminantes.sh, em janelas de 10 kb. Só consulta; não altera a montagem.
set -euo pipefail

P=$HOME/projetos/asf/seminigra
W=$P/77_triagem_contaminantes
O=$W/atipicos_sem_mascara
B=$HOME/bin/anaconda3/envs/busco/bin
NT=${NT:-/data/databases/core_nt_2026-11-21/core_nt}
FMT='6 qseqid sacc staxids pident length qstart qend evalue bitscore'
mkdir -p "$O"
log() { echo "$(date '+%F %T') $*"; }

awk -F'\t' 'NR>1 && ($3>43 || $4>150){print $1}' "$W/triagem_scaffolds.tsv" > "$O/scaffolds.ids"
log "scaffolds: $(tr '\n' ' ' < "$O/scaffolds.ids")"
seqkit grep -f "$O/scaffolds.ids" "$P/75_final/curado.fa" 2> "$O/seqkit.log" |
  seqkit sliding -W 10000 -s 10000 -g 2>> "$O/seqkit.log" > "$O/janelas.fa"
log "janelas: $(grep -c '>' "$O/janelas.fa")"
log "início: blastn"
BATCH_SIZE=100000000 CHUNK_SIZE=100000000 "$B/blastn" -task megablast -db "$NT" -query "$O/janelas.fa" -outfmt "$FMT" \
  -evalue 1e-25 -max_target_seqs 10 -max_hsps 3 -num_threads "${TB:-48}" -out "$O/blastn_core_nt.tsv.tmp"
mv "$O/blastn_core_nt.tsv.tmp" "$O/blastn_core_nt.tsv"
log "fim: blastn"
