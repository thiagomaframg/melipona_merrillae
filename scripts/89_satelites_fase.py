#!/usr/bin/env python3
"""Satélites de M. merrillae: (1) nº de janelas de 790 pb do MmerSat02 (mesma regra de 78_dimero_sat02.py) e
(2) teste de fase de ordem superior pelo espaçamento entre anotações consecutivas, com as definições da capixaba
(capixaba/anotacao/repeats/measure_satellite_periodicity.py): múltiplos k=1..6 do monômero (±10%), razão par:ímpar
e enriquecimento do resto (espaçamento mod monômero) a ±2 pb de zero, contra o esperado uniforme 5/monômero.
Entrada (só leitura): 78_satelites_figura/{sat_hits.tsv,w790.bed,units790.fa}. Rodar na raiz do projeto."""
from collections import Counter, defaultdict

S = '78_satelites_figura/'
h = defaultdict(list)
for l in open(S + 'sat_hits.tsv'):
    f = l.rstrip('\n').split('\t')
    h[(f[4], f[0])].append((int(f[1]), int(f[2]), f[3]))
for v in h.values():
    v.sort()

# (1) janelas
w = 0
usados = set()
arrays = set()
for (fam, seq), v in h.items():
    if fam != 'MmerSat02-196':
        continue
    for i, (a, b, c) in enumerate(zip(v, v[1:], v[2:])):
        if a[2] == b[2] == c[2] and b[0] - a[0] == 395 and c[0] - b[0] == 395:
            w += 1
            usados.update([(seq, a[0]), (seq, b[0]), (seq, c[0])])
            arrays.add(seq)
n_bed = sum(1 for _ in open(S + 'w790.bed'))
seqs, cur = [], []
for l in open(S + 'units790.fa'):
    if l[0] == '>':
        if cur:
            seqs.append(''.join(cur))
        cur = []
    else:
        cur.append(l.strip())
seqs.append(''.join(cur))
print('janelas de 790 pb que satisfazem a regra:', w)
print('janelas gravadas em w790.bed (teto de 4000 no script):', n_bed)
print('sequências de 790 pb usadas no consenso:', sum(len(s) == 790 for s in seqs))
print('anotações distintas envolvidas:', len(usados), '| scaffolds:', len(arrays))

# (2) fase
print()
print('familia\tunidade_pb\tn_espacamentos\tk1\tk2\tk3\tk4\tk5\tk6\tpares_pct\timpares_pct\tpar:impar\t'
      'mod_pb\tpct_resto_0±2\tesperado_pct\tenriquecimento')
for fam, monos in (('MmerSat02-196', (196, 395)), ('MmerSat01-2453', (2453,))):
    sp = []
    for (f_, seq), v in h.items():
        if f_ == fam:
            sp += [b[0] - a[0] for a, b in zip(v, v[1:]) if a[2] == b[2]]
    n = len(sp)
    for m in monos:
        k = {i: 100 * sum(i * m * 0.9 <= x <= i * m * 1.1 for x in sp) / n for i in range(1, 7)}
        par, imp = k[2] + k[4] + k[6], k[1] + k[3] + k[5]
        z = 100 * sum(x % m <= 2 or x % m >= m - 2 for x in sp) / n
        esp = 100 * 5 / m
        print('%s\t%d\t%d\t' % (fam, m, n) + '\t'.join('%.2f' % k[i] for i in range(1, 7))
              + '\t%.2f\t%.2f\t%.2f\t%d\t%.2f\t%.3f\t%.1f' % (par, imp, par / imp, m, z, esp, z / esp))
    c = Counter(sp)
    print('# %s: 10 espaçamentos mais frequentes (pb:n): ' % fam
          + ', '.join('%d:%d' % x for x in c.most_common(10)))
