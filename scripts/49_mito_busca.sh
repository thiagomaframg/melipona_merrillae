#!/bin/bash
# Busca de sequência mitocondrial na montagem C purgada de M. merrillae (arquivos "seminigra").
# Alvos: contigs.fa (= purged.fa) e hap.fa (removidos pelo purge_dups). Só leitura nas pastas de origem.
# Referências: M. scutellaris KP202303 + organela de M. capixaba CQ947 (de capixaba/anotacao/repeats/numt_revisao),
# com as mesmas sequências invertidas (sem complementar) como controle de falsos positivos.
# Parâmetros do blastn iguais aos de numt_revisao/scripts/03_busca_mtDNA.sh.
# Uso: setsid nohup bash scripts/49_mito_busca.sh > logs/49_mito_busca.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra
C=~/projetos/asf/capixaba/anotacao/repeats/numt_revisao/01_busca
W=$P/49_mitocondria; R=$W/00_refs; B=$W/01_busca
D=$P/38_purge_sat_grade/C_hc62_nhap6_s040
T=${T:-10}
mkdir -p $R $B/partes
cp -n $C/mito_refs.fa $C/mito_refs_rev.fa $R/
cp -n ~/projetos/asf/capixaba/montagem/mitogenoma/Mscutellaris_mtDNA_full.gb $R/
cd $R
[ -s mito_db.nsq ] || { cat mito_refs.fa <(sed 's/^>/>REV_/' mito_refs_rev.fa) > mito_db.fa
  makeblastdb -in mito_db.fa -dbtype nucl -out mito_db -logfile makeblastdb.log; }
grep '>' mito_db.fa
cd $B
FMT='6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen'
for S in contigs:$P/45_yahs_noec_C/contigs.fa hap:$D/hap.fa; do
  N=${S%%:*}; F=${S#*:}
  [ -s $N.vs_mito.tsv ] && continue
  rm -rf partes/$N; mkdir -p partes/$N
  seqkit split2 -p 40 -O partes/$N $F 2> partes/$N.split.log
  ls partes/$N/*.fa | xargs -P $T -I{} bash -c \
   'blastn -task blastn -query "$1" -db '"$R"'/mito_db -searchsp 20000000000000 -evalue 1e-5 -dust yes -soft_masking true -outfmt "$2" > "$1.tsv"' _ {} "$FMT"
  cat partes/$N/*.fa.tsv > $N.vs_mito.tsv.tmp && mv $N.vs_mito.tsv.tmp $N.vs_mito.tsv
  rm -rf partes/$N
  echo "$(date '+%F %T') $N: $(wc -l < $N.vs_mito.tsv) HSPs"
done
echo "49 busca ok"
