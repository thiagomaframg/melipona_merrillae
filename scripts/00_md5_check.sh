#!/usr/bin/env bash
# Verifica integridade (md5) dos arquivos entregues pelo sequenciador/fornecedor.
set -uo pipefail
R=/data/reads/asf/seminigra
OUT=$HOME/projetos/asf/seminigra/logs/md5_check.tsv
: > "$OUT"
check() { # dir md5file
  local d="$1" m="$2"
  while read -r sum name; do
    [[ -f "$d/$name" ]] || { printf "%s\t%s\tAUSENTE\n" "$d/$name" "$sum" >> "$OUT"; continue; }
    got=$(md5sum "$d/$name" | cut -d' ' -f1)
    [[ "$got" == "$sum" ]] && st=OK || st=FALHA
    printf "%s\t%s\t%s\n" "$d/$name" "$got" "$st" >> "$OUT"
  done < "$m"
}
export -f check; export OUT
( check $R/RNA/Data        $R/RNA/Data/data_md5.txt ) &
( check $R/RNA/Data/rawdata $R/RNA/Data/rawdata/data_md5.txt ) &
( check $R/HiC/Data        $R/HiC/Data/data_md5.txt ) &
( check $R/HiC/Data/rawdata $R/HiC/Data/rawdata/data_md5.txt ) &
wait
echo "concluído" >> "$OUT"
