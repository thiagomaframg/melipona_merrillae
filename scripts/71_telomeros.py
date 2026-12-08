#!/usr/bin/env python3
"""Pontas de scaffold com repetição telomérica de insetos (TTAGG)n.

Para cada ponta: fração dos 5 kb terminais coberta por trechos com >= 4 cópias seguidas de TTAGG (começo: CCTAA).
Também conta esses trechos no interior (> 5 kb das pontas). Uso: 71_telomeros.py <fasta>
"""
import re
import sys

JAN, MIN_FRAC = 5000, 0.2
PAT = {'inicio': re.compile('(?:CCTAA){4,}'), 'fim': re.compile('(?:TTAGG){4,}')}
QUALQUER = re.compile('(?:CCTAA){4,}|(?:TTAGG){4,}')


def fasta(path):
    n, s = None, []
    for l in open(path):
        if l[0] == '>':
            if n:
                yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else:
            s.append(l.strip().upper())
    yield n, ''.join(s)


achadas, interno, total = [], [], 0
for nome, s in fasta(sys.argv[1]):
    total += 1
    for ponta, trecho in (('inicio', s[:JAN]), ('fim', s[-JAN:])):
        pb = sum(len(m.group()) for m in PAT[ponta].finditer(trecho))
        if pb / min(JAN, len(s)) >= MIN_FRAC:
            achadas.append((nome, ponta, len(s), pb))
    for m in QUALQUER.finditer(s, JAN, max(JAN, len(s) - JAN)):
        if len(m.group()) >= 200:
            interno.append((nome, m.start() + 1, len(m.group())))
print(f'scaffolds: {total}; pontas com (TTAGG)n em >= {MIN_FRAC:.0%} dos {JAN} pb terminais: {len(achadas)}')
print(f'scaffolds com telômero nas duas pontas: '
      f'{len({a[0] for a in achadas if a[1] == "inicio"} & {a[0] for a in achadas if a[1] == "fim"})}')
print('scaffold\tponta\ttamanho\tpb_teloméricos')
for a in achadas:
    print(*a, sep='\t')
print(f'\ntrechos internos >= 200 pb (> {JAN} pb das pontas): {len(interno)}')
print('scaffold\tinicio\ttamanho')
for a in sorted(interno, key=lambda x: -x[2])[:40]:
    print(*a, sep='\t')
