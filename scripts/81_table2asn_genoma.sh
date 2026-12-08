#!/usr/bin/env bash
# Depósito do genoma nuclear (75_final/curado.fa) + anotação EGAPx filtrada. BioProject PRJNA1571835, BioSample SAMN65903033,
# locus_tag ADC1G2. Saída em 80_anotacao/submissao/run2/ (≈2,5 min).
set -euo pipefail
cd "$HOME/projetos/asf/seminigra"
python3 -I scripts/81_prepara_gff3_deposito.py 80_anotacao/filtro/Mmer_egapx_filtrado_funcional.gff3 80_anotacao/submissao/Mmer_ADC1G2.gff3
cd 80_anotacao/submissao
{ cat assembly_structured_comment.txt; echo; cat ../egapx/out_run/annotation_data.cmt; } > structured_comment_all.txt
mkdir -p run2
~/bin/table2asn -M n -J -c w -euk -t template.sbt -gaps-min 10 -gaps-unknown 100 -gap-type scaffold -l proximity-ligation \
  -locus-tag-prefix ADC1G2 -j "[organism=Melipona merrillae][isolate=CQ946][country=Brazil][gcode=1]" \
  -i ../../75_final/curado.fa -f Mmer_ADC1G2.gff3 -w structured_comment_all.txt -Z -o run2/Mmer.sqn -V vb > run2/table2asn.log 2>&1
