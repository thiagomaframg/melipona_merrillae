#!/bin/bash
# Depois do RepeatMasker (63_) e do TRF (68_trf.sh): buildSummary, divergência Kimura, tabelas, paisagem e genoma
# soft-mask, tudo em 63_repeats/final64 (coordenadas de 64_pontas_cortadas/contigs.fa). Mesmos passos de
# 44_repeats_anotacao/scripts/{pos_passo2,paisagem_divergencia}.sh. Os .align são os originais (coordenadas de 62_),
# usados só para a divergência: os 2.642 pb das pontas cortadas contam ali.
# Uso: bash scripts/68_repeats_pos.sh
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/63_repeats; F=$W/final64; T=$F/tabelas; U=/data/RepeatMasker/util
S1=$W/pass1/Mmer.fasta; S2=$W/pass2/Mmer.satellite_hardmasked.fasta
[ -s $F/passo1.out ] && [ -s $F/passo2.out ] && [ -s $F/trf.ok ]
mkdir -p $T; cd $T
perl $U/buildSummary.pl $F/passo1.out > passo1.summary.txt 2> buildSummary_passo1.err
perl $U/buildSummary.pl $F/passo2.out > passo2.summary.txt 2> buildSummary_passo2.err
perl $U/calcDivergenceFromAlign.pl -s passo2.divsum $S2.align > calcDiv_passo2.log 2>&1
perl $U/calcDivergenceFromAlign.pl -s passo1.divsum $S1.align > calcDiv_passo1.log 2>&1
python3 -I $P/scripts/68_tabelas_repeats.py
TMP=$(mktemp -d -p $T); trap 'rm -rf "$TMP"' EXIT
python3 -I - "$T/familias_intra_array.tsv" "$S2.align" "$TMP/p2.align" <<'PY'
import re, sys, csv
fams = {r['familia'] for r in csv.DictReader(open(sys.argv[1]), delimiter='\t') if r['intra_B'] == '1'}
pat = re.compile(r'((?:rnd|ltr)-\d+_family-\d+)#\S+')
with open(sys.argv[2]) as i, open(sys.argv[3], 'w') as o:
    for l in i:
        if '#' in l:
            l = pat.sub(lambda m: m.group(1) + '#IntraArray' if m.group(1) in fams else m.group(0), l)
        o.write(l)
PY
perl $U/calcDivergenceFromAlign.pl -s passo2_reclass.divsum $TMP/p2.align > calcDiv_reclass.log 2>&1
python3 -I $P/scripts/68_plot_divergencia.py
# soft-mask em coordenadas de 62_ e depois o corte das pontas -> coordenadas de 64_
python3 -I ~/projetos/asf/capixaba/anotacao/repeats/reconstruct_final_masked_fasta.py \
    --original $P/62_sem_organela/contigs.fa --interspersed-masked $S2.masked \
    --satellite-out $S1.out --output $TMP/softmask62.fasta > reconstrucao.log 2>&1
python3 -I - $P $TMP/softmask62.fasta $F/Mmer.softmask.contigs.fasta <<'PY'
import csv, sys
from pathlib import Path
P = Path(sys.argv[1])


def fasta(path):
    n, s = None, []
    for l in open(path):
        if l[0] == '>':
            if n:
                yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else:
            s.append(l.strip())
    yield n, ''.join(s)


corte = {r['contig']: int(r['removido_do_comeco'])
         for r in csv.DictReader(open(P / '64_pontas_cortadas/mapa.tsv'), delimiter='\t')}
final = dict(fasta(P / '64_pontas_cortadas/contigs.fa'))
masc = total = n = 0
with open(sys.argv[3], 'w') as o:
    for nome, s in fasta(sys.argv[2]):
        s = s[corte.get(nome, 0):]
        assert s.upper() == final[nome].upper(), nome
        masc += sum(map(str.islower, s))
        total += len(s)
        n += 1
        o.write(f'>{nome}\n')
        for i in range(0, len(s), 60):
            o.write(s[i:i + 60] + '\n')
assert n == len(final)
print(f'soft-mask: {masc} pb em minúsculas de {total} ({100 * masc / total:.3f}%)')
PY
echo "$(date) ok" > $F/pos.done
