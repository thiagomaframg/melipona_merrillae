#!/bin/bash
# Repetições da 75_final: converte a anotação da 69_final (só muda ptg000034l), refaz as tabelas e a paisagem de
# divergência e leva tudo aos scaffolds. Mesmos passos de 69_repeats.sh. Entradas não são alteradas.
# Uso: bash scripts/75_repeats.sh
set -euo pipefail
P=~/projetos/asf/seminigra; D=$P/75_final; R=$D/repeats; T=$R/tabelas; U=/data/RepeatMasker/util
S1=$P/63_repeats/pass1/Mmer.fasta; S2=$P/63_repeats/pass2/Mmer.satellite_hardmasked.fasta
[ -s $D/contigs.fa.fai ] && [ -s $D/curado.agp ] && [ -s $D/edicao_s7.tsv ]
TMP=$R/tmp_align          # .align filtrados (vários GB); o script não apaga nada
mkdir -p $T $TMP
python3 -I -B $P/scripts/75_converte_s7.py $S1.align $S2.align $TMP
cd $T
perl $U/buildSummary.pl $R/passo1.out > passo1.summary.txt 2> buildSummary_passo1.err
perl $U/buildSummary.pl $R/passo2.out > passo2.summary.txt 2> buildSummary_passo2.err
perl $U/calcDivergenceFromAlign.pl -s passo2.divsum $TMP/passo2.align > calcDiv_passo2.log 2>&1
perl $U/calcDivergenceFromAlign.pl -s passo1.divsum $TMP/passo1.align > calcDiv_passo1.log 2>&1
python3 -I -B $P/scripts/75_tabelas_repeats.py
python3 -I - "$T/familias_intra_array.tsv" "$TMP/passo2.align" "$TMP/passo2_reclass.align" <<'PY'
import re, sys, csv
fams = {r['familia'] for r in csv.DictReader(open(sys.argv[1]), delimiter='\t') if r['intra_B'] == '1'}
pat = re.compile(r'((?:rnd|ltr)-\d+_family-\d+)#\S+')
with open(sys.argv[2]) as i, open(sys.argv[3], 'w') as o:
    for l in i:
        if '#' in l:
            l = pat.sub(lambda m: m.group(1) + '#IntraArray' if m.group(1) in fams else m.group(0), l)
        o.write(l)
PY
perl $U/calcDivergenceFromAlign.pl -s passo2_reclass.divsum $TMP/passo2_reclass.align > calcDiv_reclass.log 2>&1
python3 -I -B $P/scripts/75_plot_divergencia.py
python3 -I -B $P/scripts/75_lift_scaffolds.py
echo "$(date '+%F %T') repeats ok" | tee $R/repeats.done
