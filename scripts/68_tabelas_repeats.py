#!/usr/bin/env python3
"""Tabelas finais da anotação de repetições (rodar na pasta de tabelas; PASS2 = pasta do passo 2).

Junta os .out do passo 1 (satélites, repetições simples) e do passo 2 (biblioteca RepeatModeler +
MmerSat03/04). Cada base é contada uma única vez, pela categoria de maior prioridade.

Reclassificação intra-array (critério do capixaba): família interspersa com >=90% da pegada em
interstícios dos arrays de satélite; só a parte dentro dos interstícios passa a "intra-array".
  A  interstícios = arrays TRF da série 197 menos o satélite anotado (comparável ao capixaba)
  B  A + lacunas <= 2453 pb entre anotações MmerSat (avalia também os arrays de MmerSat01); principal

Saídas: categorias.tsv, classes.tsv, familias_intra_array.tsv, resumo.txt
"""
import os
from collections import defaultdict

# Cópia de 44_repeats_anotacao/scripts/tabelas_repeats.py para a montagem sem adaptador (2026-11-30): só mudam as
# entradas (63_repeats/final64, coordenadas de 64_pontas_cortadas/contigs.fa) e não há contigs de organela.
P = '/home/thiagomafra/projetos/asf/seminigra'
W = P + '/63_repeats/final64'
OUT1 = W + '/passo1.out'
OUT2 = W + '/passo2.out'
CONTIGS = P + '/64_pontas_cortadas/contigs.fa'
GAP = 2453
CONF = 0.9
ORGANELA = []


def merge(iv, d=0):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + d:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def total(iv):
    return sum(e - s for s, e in iv)


def inter(a, b):
    i = j = 0
    out = []
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if e > s:
            out.append([s, e])
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def subtract(a, b):
    out, j = [], 0
    for s, e in a:
        while j < len(b) and b[j][1] <= s:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > s:
                out.append([s, b[k][0]])
            s = max(s, b[k][1])
            k += 1
        if s < e:
            out.append([s, e])
    return out


def parse(path):
    with open(path) as fh:
        for i, l in enumerate(fh):
            f = l.split()
            if i >= 3 and len(f) >= 11:
                yield f[4], int(f[5]) - 1, int(f[6]), f[9], f[10]


L, c = {}, None
for l in open(CONTIGS):
    if l[0] == '>':
        c = l[1:].split()[0]
        L[c] = 0
    else:
        L[c] += len(l.strip())
G = sum(L.values())

rec1, rec2 = list(parse(OUT1)), list(parse(OUT2))


def grupo(cf):
    top = cf.split('/')[0]
    if top == 'Satellite':
        return 'Satélite'
    if top == 'Mitochondrial':
        return 'Origem mitocondrial (NUMT)'
    if top in ('SINE', 'LINE', 'LTR', 'DNA', 'RC'):
        return {'RC': 'Rolling circle', 'DNA': 'Transposons de DNA'}.get(top, top)
    if top in ('rRNA', 'tRNA', 'snRNA', 'scRNA', 'srpRNA'):
        return 'RNAs (rRNA e outros)'
    if top == 'Unknown':
        return 'Não classificados'
    if top == 'Simple_repeat':
        return 'Repetições simples'
    if top == 'Low_complexity':
        return 'Baixa complexidade'
    return 'Outros'


INTERSPERSOS = ['SINE', 'LINE', 'LTR', 'Transposons de DNA', 'Rolling circle', 'Não classificados']
# soma de interspersos como no .tbl do RepeatMasker (sem rolling circle)
SOMA_ITP = ['SINE', 'LINE', 'LTR', 'Transposons de DNA', 'Não classificados']
# da menor para a maior prioridade
PRIOR = ['Outros', 'Baixa complexidade', 'Repetições simples', 'Não classificados', 'RNAs (rRNA e outros)',
         'Rolling circle', 'Transposons de DNA', 'LTR', 'LINE', 'SINE', 'Intra-array (associado a satélite)',
         'Origem mitocondrial (NUMT)', 'Satélite', 'Contigs da organela']

# interstícios dos arrays
sat1 = defaultdict(list)
for c, s, e, n, cf in rec1:
    if cf.startswith('Satellite'):
        sat1[c].append((s, e))
sat1 = {c: merge(v) for c, v in sat1.items()}
trf = defaultdict(list)
with open(W + '/arrays_contigs.tsv') as fh:
    next(fh)
    for l in fh:
        f = l.split('\t')
        c, _, win = f[0].partition('_sliding:')
        off = int(win.split('-')[0]) - 1 if win else 0
        s, e = off + int(f[1]) - 1, off + int(f[2])
        p, cp, m = int(f[3]), float(f[4]), float(f[5])
        k = round(p / 197.3)
        if p >= 20 and e - s >= 1000 and cp >= 5 and m >= 80 and k >= 1 and abs(p - k * 197.3) <= max(4, 0.015 * p):
            trf[c].append((s, e))
intA = {c: subtract(merge(v), sat1.get(c, [])) for c, v in trf.items()}
gaps = {c: [[a[1], b[0]] for a, b in zip(m, m[1:]) if 0 < b[0] - a[1] <= GAP] for c, m in sat1.items()}
intB = {c: merge(intA.get(c, []) + gaps.get(c, [])) for c in L}

fam = defaultdict(lambda: defaultdict(list))
famcls = {}
for c, s, e, n, cf in rec2:
    if grupo(cf) in INTERSPERSOS:
        fam[n][c].append((s, e))
        famcls[n] = cf
fam = {n: {c: merge(v) for c, v in d.items()} for n, d in fam.items()}
conf = {}
for n, d in fam.items():
    t = sum(map(total, d.values()))
    a = sum(total(inter(v, intA.get(c, []))) for c, v in d.items())
    b = sum(total(inter(v, intB.get(c, []))) for c, v in d.items())
    conf[n] = (t, a, b)
setA = {n for n, (t, a, b) in conf.items() if a >= CONF * t}
setB = {n for n, (t, a, b) in conf.items() if b >= CONF * t}
with open('familias_intra_array.tsv', 'w') as o:
    o.write('familia\tclasse\tpegada_pb\tfracao_A\tfracao_B\tintra_A\tintra_B\n')
    for n, (t, a, b) in sorted(conf.items(), key=lambda x: -x[1][0]):
        if n in setA or n in setB:
            o.write(f'{n}\t{famcls[n]}\t{t}\t{a/t:.3f}\t{b/t:.3f}\t{int(n in setA)}\t{int(n in setB)}\n')


def pinta(fams, inters):
    """pb exclusivos por (grupo, classe). fams = famílias reclassificadas nos interstícios 'inters'."""
    por_c = defaultdict(list)
    for c, s, e, n, cf in rec1 + rec2:
        g = grupo(cf)
        sub = n.split('-')[0] if g == 'Satélite' and n.startswith('MmerSat') else cf
        if g == 'Satélite' and not n.startswith('MmerSat'):
            sub = cf.split('/')[-1]
        por_c[c].append((PRIOR.index(g), g, sub, s, e))
    for n in fams:
        for c, v in fam[n].items():
            for s, e in inter(v, inters.get(c, [])):
                g = 'Intra-array (associado a satélite)'
                por_c[c].append((PRIOR.index(g), g, famcls[n], s, e))
    codes, res = {}, defaultdict(int)
    for c, n in L.items():
        if c in ORGANELA:
            res[('Contigs da organela', '-')] += n
            continue
        arr = bytearray(n)
        for pr, g, sub, s, e in sorted(por_c.get(c, []), key=lambda x: x[0]):
            k = codes.setdefault((g, sub), len(codes) + 1)
            arr[s:e] = bytes([k]) * (e - s)
        for key, k in codes.items():
            v = arr.count(k)
            if v:
                res[key] += v
    return res


cen = {'sem_reclassificacao': pinta(set(), {}), 'A': pinta(setA, intA), 'B': pinta(setB, intB)}


def grupos(res):
    g = defaultdict(int)
    for (gr, _), v in res.items():
        g[gr] += v
    return g


tab = {k: grupos(v) for k, v in cen.items()}
ordem = ['Satélite', 'Intra-array (associado a satélite)', 'Origem mitocondrial (NUMT)'] + INTERSPERSOS + [
    'RNAs (rRNA e outros)', 'Repetições simples', 'Baixa complexidade', 'Outros', 'Contigs da organela']
with open('categorias.tsv', 'w') as o:
    o.write('categoria\t' + '\t'.join(f'{k}_pb\t{k}_pct' for k in cen) + '\n')
    for g in ordem:
        o.write(g + '\t' + '\t'.join(f'{tab[k][g]}\t{100*tab[k][g]/G:.3f}' for k in cen) + '\n')
    mask = {k: sum(v for g, v in tab[k].items() if g != 'Contigs da organela') for k in cen}
    o.write('Total repetitivo (sem organela)\t' + '\t'.join(f'{mask[k]}\t{100*mask[k]/G:.3f}' for k in cen) + '\n')
    o.write('Não anotado\t' + '\t'.join(
        f'{G-sum(tab[k].values())}\t{100*(G-sum(tab[k].values()))/G:.3f}' for k in cen) + '\n')

with open('classes.tsv', 'w') as o:
    o.write('categoria\tclasse\tpb\tpct_genoma\n')
    for (g, sub), v in sorted(cen['B'].items(), key=lambda x: (ordem.index(x[0][0]), -x[1])):
        o.write(f'{g}\t{sub}\t{v}\t{100*v/G:.3f}\n')

nfam = defaultdict(int)
for n, cf in famcls.items():
    nfam[grupo(cf)] += 1
with open('resumo.txt', 'w') as o:
    def w(s):
        print(s)
        o.write(s + '\n')
    w(f'genoma: {G} pb em {len(L)} contigs')
    for k, s, idx in (('A', setA, 1), ('B', setB, 2)):
        bp = sum(conf[n][idx] for n in s)
        w(f'intra-array {k}: {len(s)} famílias; {bp} pb nos interstícios (soma por família)')
    for k in cen:
        t = tab[k]
        sat = t['Satélite'] + t['Intra-array (associado a satélite)']
        itp = sum(t[g] for g in SOMA_ITP)
        nonsat = G - sat - t['Contigs da organela']
        w(f'{k}: satélite (com intra-array) {sat/1e6:.2f} Mb ({100*sat/G:.2f}%); NUMT '
          f'{t["Origem mitocondrial (NUMT)"]/1e6:.2f} Mb; interspersos {itp/1e6:.2f} Mb ({100*itp/G:.2f}% do genoma; '
          f'{100*itp/nonsat:.2f}% do compartimento não satélite de {nonsat/1e6:.2f} Mb)')
    w('famílias interspersas anotadas por categoria: ' + ', '.join(f'{k} {v}' for k, v in sorted(nfam.items())))
    w('\ncategoria (cenário B)                      Mb       %')
    for g in ordem:
        w(f'{g:38s} {tab["B"][g]/1e6:8.2f} {100*tab["B"][g]/G:7.3f}')
