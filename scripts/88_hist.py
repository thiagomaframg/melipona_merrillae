#!/usr/bin/env python3
"""Histograma de cobertura (PB.stat) com os cortes do purge_dups, separado por satélite / não satélite.

Entradas (só leitura): 60_purge/C_hc62_nhap6_s040/{PB.stat,PB.base.cov,satellite_regions.bed,cutoffs}
Saídas: 88_purge_cortes/hist/{histograma_cortes.png,histograma_estratos.tsv,resumo.txt}
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

P = os.path.expanduser('~/projetos/asf/seminigra')
IN = P + '/60_purge/C_hc62_nhap6_s040'
OUT = P + '/88_purge_cortes/hist'
os.makedirs(OUT, exist_ok=True)
MAXD = 500

stat = np.zeros(MAXD + 1, dtype=np.int64)
for ln in open(IN + '/PB.stat'):
    d, n = ln.split()
    stat[int(d)] = int(n)

sat = {}
for ln in open(IN + '/satellite_regions.bed'):
    c, s, e = ln.split('\t')[:3]
    sat.setdefault(c, []).append((int(s), int(e)))

hs = np.zeros(MAXD + 1, dtype=np.int64)    # bases dentro de satellite_regions.bed
ho = np.zeros(MAXD + 1, dtype=np.int64)    # bases fora


def fecha(nome, cov):
    if nome is None:
        return
    m = np.zeros(len(cov), dtype=bool)
    for s, e in sat.get(nome, []):
        m[s:e] = True
    hs[:] += np.bincount(cov[m], minlength=MAXD + 1)[:MAXD + 1]
    ho[:] += np.bincount(cov[~m], minlength=MAXD + 1)[:MAXD + 1]


nome, cov = None, None
for ln in open(IN + '/PB.base.cov'):
    if ln[0] == '>':
        fecha(nome, cov)
        nome, tam = ln[1:].split()
        cov = np.zeros(int(tam), dtype=np.int64)
        continue
    s, e, d = map(int, ln.split())
    cov[s - 1:e] = min(d, MAXD)
fecha(nome, cov)


def mediana(h):
    return int(np.searchsorted(np.cumsum(h), h.sum() / 2))


cuts = [int(x) for x in open(IN + '/cutoffs').read().split()]
tot = hs + ho
resumo = [
    'cortes no arquivo: %s' % ' '.join(map(str, cuts)),
    'usados pelo purge_dups: low=%d dip=%d high=%d' % (cuts[0], cuts[3], cuts[5]),
    'bases PB.stat: %d; PB.base.cov: %d; diferença absoluta somada por profundidade: %d'
    % (stat.sum(), tot.sum(), np.abs(stat - tot).sum()),
    'bases em satellite_regions.bed: %d (%.1f%%)' % (hs.sum(), 100 * hs.sum() / tot.sum()),
    'mediana de cobertura por base: todas %d; satélite %d; fora %d' % (mediana(tot), mediana(hs), mediana(ho)),
    'moda (>5x): todas %d; satélite %d; fora %d' % tuple(6 + int(np.argmax(h[6:])) for h in (tot, hs, ho)),
]
for nom, h in (('todas', stat), ('satélite', hs), ('fora', ho)):
    f = h / h.sum()
    resumo.append('fração %-9s <=5: %.4f  6-46: %.4f  47-189: %.4f  >189: %.4f'
                  % (nom, f[:6].sum(), f[6:47].sum(), f[47:190].sum(), f[190:].sum()))
open(OUT + '/resumo.txt', 'w').write('\n'.join(resumo) + '\n')
print('\n'.join(resumo))

with open(OUT + '/histograma_estratos.tsv', 'w') as fo:
    fo.write('profundidade\tPB.stat\tsatelite\tfora_satelite\n')
    for d in range(MAXD + 1):
        fo.write('%d\t%d\t%d\t%d\n' % (d, stat[d], hs[d], ho[d]))

x = np.arange(MAXD + 1)
fig, ax = plt.subplots(figsize=(10, 5.2))
ax.plot(x, stat / 1e6, color='black', lw=1.6, label='all bases (PB.stat)')
ax.plot(x, hs / 1e6, color='#D55E00', lw=1.4, label='inside satellite_regions.bed')
ax.plot(x, ho / 1e6, color='#0072B2', lw=1.4, label='outside satellite')
top = stat[:201].max() / 1e6 * 1.18
usados = {0: 'low', 3: 'transition', 5: 'high'}
for i, v in enumerate(cuts):
    if v < -15:
        continue
    if i in usados:
        ax.axvline(v, color='#222222', lw=1.1, ls='--')
        ax.text(v + 1, top * 0.97, '%s = %d' % (usados[i], v), rotation=90, va='top', fontsize=8)
    else:
        ax.axvline(v, color='#999999', lw=0.9, ls=':')
        ax.text(v + 1, top * 0.70, '%d (not used)' % v, rotation=90, va='top', fontsize=8, color='#666666')
for v in (35, 55):
    ax.axvline(v, color='#009E73', lw=0.8, ls='-.')
    ax.text(v + 1, top * 0.40, 'test %d' % v, rotation=90, va='top', fontsize=8, color='#009E73')
ax.set_xlim(-14, 200)
ax.set_ylim(0, top)
ax.set_xlabel('read depth (x)')
ax.set_ylabel('assembly bases (Mb) per 1x bin')
ax.legend(frameon=False, loc='upper right', bbox_to_anchor=(0.93, 1.0))
fig.tight_layout()
fig.savefig(OUT + '/histograma_cortes.png', dpi=200)
