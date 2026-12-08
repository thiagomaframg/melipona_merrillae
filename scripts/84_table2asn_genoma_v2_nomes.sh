#!/usr/bin/env bash
# Depósito com os nomes de isoformas ajustados (scripts/83_nomes_isoformas.py). Mesma receita do run4
# (82_table2asn_genoma_v2.sh, sem -locus-tag-prefix), mudando só o GFF3 de entrada e a pasta de saída (run5).
set -euo pipefail
cd "$HOME/projetos/asf/seminigra"
python3 -I scripts/81_prepara_gff3_deposito.py 80_anotacao/filtro_v2/Mmer_egapx_v2_funcional.gff3 80_anotacao/submissao/Mmer_v2_ADC1G2.gff3
python3 -I scripts/83_nomes_isoformas.py 80_anotacao/submissao/Mmer_v2_ADC1G2.gff3 80_anotacao/submissao/Mmer_v2_nomes_ADC1G2.gff3
cd 80_anotacao/submissao
mkdir -p run5
~/bin/table2asn -M n -J -c w -euk -t template.sbt -gaps-min 10 -gaps-unknown 100 -gap-type scaffold -l proximity-ligation \
  -j "[organism=Melipona merrillae][isolate=CQ946][country=Brazil][gcode=1]" \
  -i ../../75_final/curado.fa -f Mmer_v2_nomes_ADC1G2.gff3 -w structured_comment_all.txt -Z -o run5/Mmer.sqn -V vb > run5/table2asn.log 2>&1
