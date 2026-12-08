#!/usr/bin/env python3
"""Unidade de 395 pb do MmerSat02-196 (análogo a 15_dimero_sat02.sh da capixaba). O .out final tem fragmentos fundidos, então o
início do hit não fixa a fase: janelas de 790 pb com hits consecutivos a 395 pb (mesma fita) são re-faseadas por rotação
contra uma semente (3 iterações). Saídas em 78_satelites_figura/."""
import subprocess, random
import numpy as np
from collections import defaultdict
O = '/home/thiagomafra/projetos/asf/seminigra/78_satelites_figura/'
G = '/home/thiagomafra/projetos/asf/seminigra/75_final/curado.fa'
h = defaultdict(list)
for l in open(O + 'sat_hits.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[4] == 'MmerSat02-196': h[f[0]].append((int(f[1]), f[3]))
w = []
for s, v in h.items():
    v.sort()
    for a, b, c in zip(v, v[1:], v[2:]):
        if a[1] == b[1] == c[1] and b[0] - a[0] == 395 and c[0] - b[0] == 395:
            st = '-' if a[1] == 'C' else '+'
            # fita -: a janela de 790 pb em coordenadas do genoma começa em a[0]-1
            w.append((s, a[0] - 1, a[0] - 1 + 790, st))
print('janelas de 790 pb em fase (2 espaçamentos de 395):', len(w))
random.seed(1); random.shuffle(w); w = w[:4000]
with open(O + 'w790.bed', 'w') as fh:
    for i, (s, a, b, st) in enumerate(w): fh.write(f'{s}\t{a}\t{b}\tw{i}\t0\t{st}\n')
subprocess.run(['bedtools', 'getfasta', '-fi', G, '-bed', O + 'w790.bed', '-s', '-fo', O + 'units790.fa'], check=True, stderr=subprocess.DEVNULL)
seqs, cur = [], []
for line in open(O + 'units790.fa'):
    if line.startswith('>'):
        if cur: seqs.append(''.join(cur).upper()); cur = []
    else: cur.append(line.strip())
if cur: seqs.append(''.join(cur).upper())
code = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
S = np.array([[code.get(c, 9) for c in s] for s in seqs if len(s) == 790])
print('sequências:', S.shape)
# janelas deslizantes: para cada sequência, 395 rotações de 395 pb
idx = np.arange(395)[:, None] + np.arange(395)[None, :]
seed = S[0][:395]
for it in range(4):
    best = np.zeros(len(S), int); sc = np.zeros(len(S))
    for i, s in enumerate(S):
        m = (s[idx] == seed).sum(1)
        best[i] = m.argmax(); sc[i] = m.max()
    U = np.array([s[b:b + 395] for s, b in zip(S, best)])
    cons = np.zeros(395, int); cv = np.zeros(395)
    for p in range(395):
        c = np.bincount(U[:, p][U[:, p] < 4], minlength=4); cons[p] = c.argmax(); cv[p] = 100 * c.max() / len(U)
    seed = cons
    print(f'iteração {it}: identidade média à semente {sc.mean()/3.95:.1f}%, conservação média {cv.mean():.1f}%')
cs = ''.join('ACGT'[i] for i in cons)
open(O + 'consensus395.fa', 'w').write('>MmerSat02_unit395\n' + cs + '\n')
open(O + 'conservation395.tsv', 'w').write('pos\tbase\tcons_pct\n' + ''.join(f'{i+1}\t{cs[i]}\t{cv[i]:.2f}\n' for i in range(395)))
for a in range(0, 395, 25): print(f'  {a+1}-{min(a+25,395)}: {cv[a:a+25].mean():.1f}%')
