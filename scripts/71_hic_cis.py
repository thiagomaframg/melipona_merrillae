#!/usr/bin/env python3
"""Contatos Hi-C dos scaffolds finais: fração cis/trans por contig e por scaffold, a partir de out_JBAT.* ('juicer pre -a').

Uso: 71_hic_cis.py <pasta com out_JBAT.txt, out_JBAT.assembly e out_JBAT.liftover.agp>   (env 'cooler')
"""
import pathlib
import sys

import numpy as np
import pandas as pd

D = pathlib.Path(sys.argv[1])
frag, groups = {}, []
for line in open(D / 'out_JBAT.assembly'):
    if line.startswith('>'):
        name, idx, n = line[1:].split()
        frag[int(idx)] = int(n)
    elif line.strip():
        groups.append([int(x) for x in line.split()])
fini, sini, pos = [], [], 0
for g in groups:
    sini.append(pos)
    for k in g:
        fini.append(pos)
        pos += frag[abs(k)]
fini, sini = np.array(fini), np.array(sini)
c = dict.fromkeys(['pares', 'mesmo_fragmento', 'mesmo_fragmento_>=1kb', 'mesmo_fragmento_>=20kb',
                   'mesmo_scaffold', 'entre_scaffolds'], 0)
for ch in pd.read_csv(D / 'out_JBAT.txt', sep=r'\s+', header=None, usecols=[2, 6], chunksize=5_000_000):
    x, y = ch[2].to_numpy(), ch[6].to_numpy()
    mf = np.searchsorted(fini, x, 'right') == np.searchsorted(fini, y, 'right')
    ms = np.searchsorted(sini, x, 'right') == np.searchsorted(sini, y, 'right')
    d = np.abs(x - y)
    c['pares'] += len(x)
    c['mesmo_fragmento'] += int(mf.sum())
    c['mesmo_fragmento_>=1kb'] += int((mf & (d >= 1000)).sum())
    c['mesmo_fragmento_>=20kb'] += int((mf & (d >= 20000)).sum())
    c['mesmo_scaffold'] += int(ms.sum())
    c['entre_scaffolds'] += int((~ms).sum())
print('fragmento = contig (o scaffold_2 tem 2; o trecho removido entra como sequência à parte)')
for k, v in c.items():
    print(f'{k}\t{v}\t{100 * v / c["pares"]:.2f}%')
