#!/usr/bin/env bash
# Mesma receita de 81_table2asn_genoma.sh, com a anotação filtro_v2 (sem os 45 genes). Saída em 80_anotacao/submissao/run4/.
# Diferença para a 81: SEM -locus-tag-prefix. Com essa opção o table2asn renumera os locus_tag em sequência (run1-run3),
# e eles deixam de bater com o GFF3 e as tabelas; sem ela ficam os do GFF3 (já com o prefixo ADC1G2).
# run1, run2 e Mmer_ADC1G2.gff3 (versão com os 45 genes) ficam como estavam.
set -euo pipefail
cd "$HOME/projetos/asf/seminigra"
python3 -I scripts/81_prepara_gff3_deposito.py 80_anotacao/filtro_v2/Mmer_egapx_v2_funcional.gff3 80_anotacao/submissao/Mmer_v2_ADC1G2.gff3
cd 80_anotacao/submissao
mkdir -p run4
~/bin/table2asn -M n -J -c w -euk -t template.sbt -gaps-min 10 -gaps-unknown 100 -gap-type scaffold -l proximity-ligation \
  -j "[organism=Melipona merrillae][isolate=CQ946][country=Brazil][gcode=1]" \
  -i ../../75_final/curado.fa -f Mmer_v2_ADC1G2.gff3 -w structured_comment_all.txt -Z -o run4/Mmer.sqn -V vb > run4/table2asn.log 2>&1
