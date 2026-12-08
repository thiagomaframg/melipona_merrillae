#!/usr/bin/env python3
"""Biblioteca do passo 2 (rodar em 44_repeats_anotacao/triagem_final).

Parte de modeler/Mmer_RMdb-families.fa (= consensi.fa.classified) e:
  - famílias mitocondriais (>=50% do consenso alinhado ao mtDNA E >=50% da pegada genômica
    similar ao mtDNA; o 2º critério exclui acertos de baixa complexidade) -> #Mitochondrial/NUMT
  - variantes de satélite (>=50% do consenso alinhado a um MmerSat) -> #Satellite/MmerSatNN
  - acrescenta MmerSat03-146, MmerSat03-290 e MmerSat04-115 (01 e 02 já estão em N no genoma)
As demais mantêm a classe do RepeatClassifier. Gera ../lib/Mmer_passo2.fa e Mmer_passo2_alteracoes.tsv.
"""
import csv

W = '/home/thiagomafra/projetos/asf/seminigra/44_repeats_anotacao'
MITO_MIN = 0.5  # vale para cons_mito e peg_mito

mito = {r['fam']: r for r in csv.DictReader(open('fam_mito.tsv'), delimiter='\t')}
tri = {r['fam']: r for r in csv.DictReader(open('triagem_familias.tsv'), delimiter='\t')}

novo, alter = {}, []
for fam, r in tri.items():
    m = mito[fam]
    if min(float(m['cons_mito']), float(m['peg_mito'])) >= MITO_MIN:
        novo[fam] = 'Mitochondrial/NUMT'
        alter.append((fam, m['classe_rm'], novo[fam], f"cons_mito={m['cons_mito']}; peg_mito={m['peg_mito']}"))
    elif r['classe'] == 'variante_MmerSat':
        novo[fam] = 'Satellite/' + r['sat'].split('-')[0]
        alter.append((fam, m['classe_rm'], novo[fam], f"sim_sat={r['sim_sat']} ({r['sat']})"))

n = extra = 0
with open(W + '/lib/Mmer_passo2.fa', 'w') as o:
    for l in open(W + '/modeler/Mmer_RMdb-families.fa'):
        if l[0] == '>':
            n += 1
            head = l[1:].split()[0]
            fam = head.split('#')[0]
            o.write(f'>{fam}#{novo[fam]}\n' if fam in novo else f'>{head}\n')
        else:
            o.write(l)
    keep = False
    for l in open(W + '/lib/MmerSats_v1.fa'):
        if l[0] == '>':
            keep = l[1:].startswith(('MmerSat03', 'MmerSat04'))
            extra += keep
        if keep:
            o.write(l if l.endswith('\n') else l + '\n')

with open(W + '/lib/Mmer_passo2_alteracoes.tsv', 'w') as o:
    o.write('fam\tclasse_repeatclassifier\tclasse_passo2\tevidencia\n')
    for a in sorted(alter, key=lambda a: a[2]):
        o.write('\t'.join(a) + '\n')

print(f'{n} famílias do RepeatModeler + {extra} satélites = {n + extra} sequências; {len(alter)} reclassificadas')
for a in sorted(alter, key=lambda a: a[2]):
    print('\t'.join(a))
