#!/bin/bash
# Baixa o core_nt, o clustered_nr e o taxdb atuais do NCBI em pastas novas, confere, apaga os arquivos dos bancos
# antigos e roda a triagem de contaminantes (53_triagem_contaminantes.sh tudo). Pedido do usuário em 2026-11-29.
# Retomável: volumes já conferidos são pulados. Os antigos só são apagados depois de os dois novos passarem.
# Uso: nohup setsid bash scripts/54_atualiza_bancos.sh > logs/54_atualiza_bancos.log 2>&1 &
set -euo pipefail
P=$HOME/projetos/asf/seminigra
B=/data/databases
URL=https://ftp.ncbi.nlm.nih.gov/blast/db
export BLASTBIN=${BLASTBIN:-$HOME/bin/anaconda3/envs/busco/bin}
J=${J:-12}
ESTADO=$P/logs/54_estado
mkdir -p "$ESTADO"
rm -f "$ESTADO/falhou" "$ESTADO/fim"
log() { echo "$(date '+%F %T') $*"; }
trap 's=$?; if [ $s -ne 0 ]; then log "FALHOU (saída $s)"; echo "$s" > "$ESTADO/falhou"; fi' EXIT

meta() { python3 -I -c 'import json,sys; v=json.load(open(sys.argv[1]))[sys.argv[2]]; print("\n".join(v) if isinstance(v,list) else v)' "$@"; }
W="wget -nv --tries=20 --waitretry=30 --retry-on-http-error=429,500,502,503,504 --timeout=120"

pega() {            # pega <url .tar.gz>, na pasta atual: baixa, confere md5, extrai (um por vez) e apaga o pacote
  local u=$1 f=${1##*/} t
  [ -e ".ok/$f.md5" ] && return 0
  for t in 1 2 3 4 5; do
    if $W -c "$u" && $W -O "$f.md5" "$u.md5"; then
      md5sum -c --quiet "$f.md5" && break
      rm -f "$f"
    fi
    sleep 60
  done
  md5sum -c --quiet "$f.md5" || { echo "falha definitiva: $f"; return 1; }
  flock .extrai.lock tar -I pigz -xf "$f"
  mv "$f.md5" ".ok/$f.md5"
  rm -f "$f"
  echo "$(date '+%F %T') pronto: $f"
}
export -f pega
export W
export SHELL=/bin/bash

baixa() {           # baixa <banco> <nucl|prot> <njs|pjs>
  local db=$1 tipo=$2 ext=$3 j=$1-$2-metadata.json rel dir n lido
  $W -O "$ESTADO/tmp_$j" "$URL/$j"
  rel=$(meta "$ESTADO/tmp_$j" last-updated); rel=${rel%%T*}
  # retomada: se já há uma pasta em andamento deste banco, continua nela
  if [ -s "$ESTADO/$db.dir" ]; then dir=$(cat "$ESTADO/$db.dir"); rm -f "$ESTADO/tmp_$j"
  else dir=$B/${db}_$rel; mkdir -p "$dir/.ok"; echo "$dir" > "$ESTADO/$db.dir"; mv "$ESTADO/tmp_$j" "$dir/$j"; fi
  cd "$dir"
  log "$db: versão $(meta $j last-updated), $(meta $j number-of-volumes) volumes -> $dir"
  meta $j files | sed 's#^ftp://#https://#' | sort | parallel -j "$J" --delay 1 --halt soon,fail=1 pega {}
  pega "$URL/taxdb.tar.gz"
  # conferência: todos os pacotes, versão no NCBI inalterada e contagem lida pelo BLAST igual à publicada
  n=$(ls .ok | grep -c "^$db\.")
  [ "$n" = "$(meta $j files | wc -l)" ] || { log "$db: $n pacotes prontos, esperado $(meta $j files | wc -l)"; return 1; }
  $W -O .metadata_agora.json "$URL/$j"
  [ "$(meta .metadata_agora.json last-updated)" = "$(meta $j last-updated)" ] ||
    { log "$db: o NCBI publicou outra versão durante o download; conferir antes de usar"; return 1; }
  lido=$("$BLASTBIN/blastdbcmd" -db "$dir/$db" -info | grep -oP '[0-9,]+(?= sequences)' | head -1 | tr -d ,)
  [ "$lido" = "$(meta $j number-of-sequences)" ] && [ "$(meta $db.$ext number-of-sequences)" = "$lido" ] ||
    { log "$db: contagem inconsistente (lida $lido, publicada $(meta $j number-of-sequences))"; return 1; }
  "$BLASTBIN/blastdbcmd" -db "$dir/$db" -info | sed -n '1,/Volumes:/p'
  log "$db: conferido ($lido sequências)"
}

apaga_antigos() {   # apaga_antigos <pasta antiga> <banco> <pasta nova>
  local velha=$1 db=$2 nova=$3 f
  [ -d "$velha" ] || return 0
  cd /
  if ps -eo args= | grep -F "$velha/" | grep -qv grep || [ -n "$(lsof -t +D "$velha" 2>/dev/null)" ]; then
    log "NÃO apagado, em uso: $velha"; return 0
  fi
  cd "$velha"
  : > "$ESTADO/apagados_$db.txt"
  for f in *; do
    [ -f "$f" ] || continue
    if [[ $f =~ ^$db\.([0-9]+\.)?[np][a-z]{2,3}$ || $f =~ ^check || $f == "$db"-*-metadata.json || -e $nova/$f ]]; then
      ls -l --time-style=long-iso -- "$f" >> "$ESTADO/apagados_$db.txt"
      rm -f -- "$f"
    fi
  done
  log "$velha: $(wc -l < "$ESTADO/apagados_$db.txt") arquivos apagados; restaram: $(ls -A | tr '\n' ' ')"
}

baixa core_nt nucl njs
baixa clustered_nr prot pjs
NOVO_NT=$(cat "$ESTADO/core_nt.dir"); NOVO_NR=$(cat "$ESTADO/clustered_nr.dir")
apaga_antigos "$B/core_nt_set26" core_nt "$NOVO_NT"
apaga_antigos "$B/clustered_nr_10-26" clustered_nr "$NOVO_NR"
log "bancos prontos; iniciando a triagem de contaminantes"
cd "$P"
# taxdump atual numa pasta do projeto (o de /data/databases é de 2025 e não é alterado)
TD=$P/53_triagem_contaminantes/taxdump
mkdir -p "$TD"
if [ ! -s "$TD/fullnamelineage.dmp" ]; then
  $W -O "$TD/new_taxdump.tar.gz" https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz
  tar -xzf "$TD/new_taxdump.tar.gz" -C "$TD" fullnamelineage.dmp merged.dmp
fi
TAXDUMP=$TD NT=$NOVO_NT/core_nt NR=$NOVO_NR/clustered_nr bash scripts/53_triagem_contaminantes.sh tudo
log "fim"
touch "$ESTADO/fim"
