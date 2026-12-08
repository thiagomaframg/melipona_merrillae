#!/usr/bin/env python3
"""QV e cobertura separados em arrays de satélite x resto da montagem final (anotação de 75_final/repeticoes).

arrays de satélite = anotações Satellite/* mais as famílias intra-array; resto = todo o complemento.

Uso (env 'cooler'):
  76_estratifica.py cobertura
      janelas de 10 kb do mosdepth (76_qualidade_75final/map) com >= 90% ou <= 10% de arrays
  meryl-lookup -bed -sequence <asm> -mers <asm.0.meryl> | 76_estratifica.py erros
      k-mers da montagem ausentes nas leituras, contados por classe (pelo ponto médio) e convertidos em QV
"""
import math
import pathlib
import sys

import numpy as np
import pandas as pd

P = pathlib.Path.home() / 'projetos/asf/seminigra'
K = 21
GFF = P / '75_final/repeticoes/Mmer_scaffolds.repeats.gff3'
FAI = P / '75_final/curado.fa.fai'

tam = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(FAI)}
mask = {s: np.zeros(n, dtype=bool) for s, n in tam.items()}
for l in open(GFF):
    if l[0] == '#':
        continue
    f = l.rstrip('\n').split('\t')
    if 'class=Satellite' in f[8] or 'intra_array_family=yes' in f[8]:
        mask[f[0]][int(f[3]) - 1:int(f[4])] = True
total = sum(tam.values())
em_sat = sum(int(m.sum()) for m in mask.values())
classes = ('arrays de satélite', 'resto')
bp = {classes[0]: em_sat, classes[1]: total - em_sat}

if sys.argv[1] == 'cobertura':
    d = pd.read_csv(P / '76_qualidade_75final/map/ont.regions.bed.gz', sep='\t', header=None,
                    usecols=[0, 1, 2, 3], names=['s', 'i', 'f', 'cov'])
    d['frac'] = [mask[s][i:f].mean() for s, i, f in zip(d.s, d.i, d.f)]
    print(f'arrays de satélite: {em_sat} de {total} pb ({100 * em_sat / total:.2f}%)')
    print('classe\tjanelas\tpb\tcobertura_mediana\tp10\tp90\tcobertura_média')
    for nome, sel in ((classes[0], d.frac >= 0.9), (classes[1], d.frac <= 0.1), ('mistas', (d.frac > 0.1) & (d.frac < 0.9)),
                      ('todas', d.frac >= 0)):
        x = d[sel]
        w = x.f - x.i
        print(nome, len(x), int(w.sum()), f'{x["cov"].median():.1f}', f'{x["cov"].quantile(.1):.1f}',
              f'{x["cov"].quantile(.9):.1f}', f'{(x["cov"] * w).sum() / w.sum():.1f}', sep='\t')
elif sys.argv[1] == 'erros':
    err = dict.fromkeys(classes, 0)
    for ch in pd.read_csv(sys.stdin, sep='\t', header=None, usecols=[0, 1], names=['s', 'i'], chunksize=2_000_000):
        for s, g in ch.groupby('s', sort=False):
            meio = g.i.to_numpy() + K // 2
            n = int(mask[s][meio].sum())
            err[classes[0]] += n
            err[classes[1]] += len(meio) - n
    print('classe\tpb\tkmers_ausentes\tfração\tQV')
    for nome, e, n in ((c, err[c], bp[c]) for c in classes):
        fr = e / n
        qv = -10 * math.log10(1 - (1 - fr) ** (1 / K)) if e else float('inf')
        print(nome, n, e, f'{100 * fr:.3f}%', f'{qv:.2f}', sep='\t')
    print(f'total de k-mers ausentes: {sum(err.values())}  (conferir com o .qv do Merqury; o denominador aqui é pb, '
          'não k-mers)')
else:
    sys.exit(__doc__)
