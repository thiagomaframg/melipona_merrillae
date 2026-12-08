#!/usr/bin/env python3
"""Contatos Hi-C cis/trans por contig e por scaffold, a partir da saída de 'juicer pre' (sem -a) na entrada padrão.

Mesma conta do 71_hic_cis.py, mas por nome de sequência: um contig dividido em componentes no juicer.agp (o scaffold_7
da 75_final) conta como um só. Os contigs vêm do curado.agp; cada trecho removido entra como sequência à parte.
Uso (env 'cooler'): juicer pre <yahs.bin> juicer.agp <contigs.fai> | 76_hic_cis.py curado.agp
"""
import sys

import numpy as np
import pandas as pd

inicios = {}
for linha in open(sys.argv[1]):
    f = linha.rstrip('\n').split('\t')
    if f[0][0] != '#' and f[4] == 'W':
        inicios.setdefault(f[0], []).append(int(f[1]))
varios = {s: np.array(sorted(v)) for s, v in inicios.items() if len(v) > 1}
c = dict.fromkeys(['pares', 'mesmo_fragmento', 'mesmo_fragmento_>=1kb', 'mesmo_fragmento_>=20kb',
                   'mesmo_scaffold', 'entre_scaffolds'], 0)
for ch in pd.read_csv(sys.stdin, sep=r'\s+', header=None, usecols=[1, 2, 5, 6], chunksize=5_000_000):
    s1, x, s2, y = ch[1].to_numpy(), ch[2].to_numpy(), ch[5].to_numpy(), ch[6].to_numpy()
    ms = s1 == s2
    mf = ms.copy()
    for s, v in varios.items():
        k = np.flatnonzero(ms & (s1 == s))
        mf[k] = np.searchsorted(v, x[k], 'right') == np.searchsorted(v, y[k], 'right')
    d = np.abs(x - y)
    c['pares'] += len(x)
    c['mesmo_fragmento'] += int(mf.sum())
    c['mesmo_fragmento_>=1kb'] += int((mf & (d >= 1000)).sum())
    c['mesmo_fragmento_>=20kb'] += int((mf & (d >= 20000)).sum())
    c['mesmo_scaffold'] += int(ms.sum())
    c['entre_scaffolds'] += int((~ms).sum())
print(f'fragmento = contig; scaffolds com mais de um contig: {", ".join(varios) or "nenhum"}')
for k, v in c.items():
    print(f'{k}\t{v}\t{100 * v / c["pares"]:.2f}%')
