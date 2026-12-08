#!/bin/bash
# Paisagem de divergência (Kimura, ajustado para CpG) com a mesma classificação das tabelas:
# renomeia nos .align as famílias intra-array (critério B) antes do calcDivergenceFromAlign.pl.
# A renomeação vale para a família inteira (>=90% dela está nos interstícios).
set -euo pipefail
W=~/projetos/asf/seminigra/44_repeats_anotacao; export TAB=${TAB:-tabelas}; T=$W/$TAB; D2=$W/${PASS2:-pass2}
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
python3 -I - "$T/familias_intra_array.tsv" "$D2/Mmer.satellite_hardmasked.fasta.align" "$TMP/p2.align" <<'PY'
import re, sys, csv
fams = {r['familia'] for r in csv.DictReader(open(sys.argv[1]), delimiter='\t') if r['intra_B'] == '1'}
pat = re.compile(r'((?:rnd|ltr)-\d+_family-\d+)#\S+')
with open(sys.argv[2]) as i, open(sys.argv[3], 'w') as o:
    for l in i:
        if '#' in l:
            l = pat.sub(lambda m: m.group(1) + '#IntraArray' if m.group(1) in fams else m.group(0), l)
        o.write(l)
PY
perl /data/RepeatMasker/util/calcDivergenceFromAlign.pl -s $T/passo2_reclass.divsum $TMP/p2.align > $T/calcDiv_reclass.log 2>&1
python3 -I $W/scripts/plot_divergencia.py
