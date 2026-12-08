#!/usr/bin/env bash
# Depósito da anotação filtro_v3 (parciais revistos, 04/12/2026). Mesma receita do run5
# (84_table2asn_genoma_v2_nomes.sh), mudando o GFF3 de entrada e a pasta de saída (run6).
set -euo pipefail
cd "$HOME/projetos/asf/seminigra"
python3 -I scripts/81_prepara_gff3_deposito.py 80_anotacao/filtro_v3/Mmer_egapx_v3_funcional.gff3 80_anotacao/submissao/Mmer_v3_ADC1G2.gff3
python3 -I scripts/83_nomes_isoformas.py 80_anotacao/submissao/Mmer_v3_ADC1G2.gff3 80_anotacao/submissao/Mmer_v3_nomes_ADC1G2.gff3
cd 80_anotacao/submissao
mkdir -p run6
~/bin/table2asn -M n -J -c w -euk -t template.sbt -gaps-min 10 -gaps-unknown 100 -gap-type scaffold -l proximity-ligation \
  -j "[organism=Melipona merrillae][isolate=CQ946][country=Brazil][gcode=1]" \
  -i ../../75_final/curado.fa -f Mmer_v3_nomes_ADC1G2.gff3 -w structured_comment_all.txt -Z -o run6/Mmer.sqn -V vb > run6/table2asn.log 2>&1
