#!/bin/bash
# Anotações independentes do mitogenoma, na parte única (do fim da repetição em tandem até o início dela, em linha):
# MitoFinder (MiTFi e ARWEN; referência M. scutellaris), MITOS2 (RefSeq89 Metazoa, dados baixados no trabalho de
# capixaba, só leitura), MiTFi direto, ARWEN e tRNAscan-SE. Procedimento de capixaba
# (montagem/mitogenoma_organela_CQ947/scripts/05_anotar.sh); a repetição fica fora porque trava o MITOS2/MiTFi.
# Uso: bash scripts/49_com_guard.sh scripts/49_mito_anota.sh parte_unica.fa nome_da_saida
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria
FA=$(readlink -f "$1"); O=$W/09_anotacao/$2
REFGB=$W/00_refs/Mscutellaris_mtDNA_full.gb
MITOSREF=~/projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947/00_entrada/mitos_ref
MF=~/bin/MitoFinder/mitofinder
PY2=~/bin/anaconda3/envs/mitofinder_py2/bin/python2
[ -e "$O" ] && { echo "já existe: $O"; exit 1; }
mkdir -p $O/{mitofinder_mitfi,mitofinder_arwen,mitos2,trna}
seqkit seq -w70 $FA | sed 's/^>.*/>Mmer_mt/' > $O/mt.fasta
( cd $(dirname $MF)/mitfi && java -Xmx4g -jar mitfi.jar -fasta -top -bstrands -code 5 $O/mt.fasta ) > $O/trna/mitfi.txt 2> $O/trna/mitfi.err || echo "MiTFi falhou"
~/bin/arwen -mt -gcinvert -w -o $O/trna/arwen.txt $O/mt.fasta > $O/trna/arwen.log 2>&1 || echo "ARWEN falhou"
tRNAscan-SE -O -D -X 0 -o $O/trna/trnascan_O.txt $O/mt.fasta > $O/trna/trnascan.log 2>&1 || echo "tRNAscan falhou"
for t in mitfi arwen; do
  ( cd $O/mitofinder_$t
    cp ../mt.fasta mt.fasta
    PATH=$(dirname $PY2):$PATH $PY2 $MF -j Mmer -a mt.fasta -r $REFGB -o 5 -p 4 -t $t > run.log 2>&1 ) || echo "MitoFinder $t falhou"
done
runmitos.py -i $O/mt.fasta -c 5 --linear -o $O/mitos2 -R $MITOSREF -r refseq89m --noplots > $O/mitos2/run.log 2>&1 || echo "MITOS2 falhou"
echo "49 anota ok"
