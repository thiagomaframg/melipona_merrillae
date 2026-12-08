#!/usr/bin/env python3
"""Onde caem os eventos do CRAQ: distância à ponta do contig e fração de satélite em volta (anotação de 75_final).

CRE/CRH = erro regional / variante heterozigótica regional; CSE/CSH = erro estrutural / variante estrutural
heterozigótica. Uso (env 'cooler'): 76_craq_eventos.py
"""
import pathlib

import numpy as np

P = pathlib.Path.home() / 'projetos/asf/seminigra'
C = P / '76_qualidade_75final/craq/runAQI_out'
GFF = P / '75_final/repeticoes/Mmer_scaffolds.repeats.gff3'
PONTA, VOLTA = 10_000, 5_000

tam = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(P / '75_final/curado.fa.fai')}
mask = {s: np.zeros(n, dtype=bool) for s, n in tam.items()}
for l in open(GFF):
    if l[0] == '#':
        continue
    f = l.rstrip('\n').split('\t')
    if 'class=Satellite' in f[8] or 'intra_array_family=yes' in f[8]:
        mask[f[0]][int(f[3]) - 1:int(f[4])] = True
contigs = {}
for l in open(P / '75_final/curado.agp'):
    f = l.rstrip('\n').split('\t')
    if f[0][0] != '#' and f[4] == 'W':
        contigs.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[5]))

print(f'tipo\ttotal\tna_ponta_de_contig_(<={PONTA}_pb)\tinteriores\tinteriores_em_satélite_(>=90%_em_±{VOLTA}_pb)'
      '\tinteriores_fora_(<=10%)')
lista = []
for pasta, tipo in (('strER_out', 'CSE'), ('strER_out', 'CSH'), ('locER_out', 'CRE'), ('locER_out', 'CRH')):
    total = ponta = sat = fora = 0
    for l in open(C / pasta / f'out_final.{tipo}.bed'):
        s, i, f = l.split('\t')[:3]
        meio = min(max((int(i) + int(f)) // 2, 1), tam[s])
        total += 1
        d, ctg = min((min(abs(meio - a), abs(b - meio)), c) for a, b, c in contigs[s])
        frac = mask[s][max(0, meio - VOLTA):meio + VOLTA].mean()
        if d <= PONTA:
            ponta += 1
        else:
            sat += frac >= 0.9
            fora += frac <= 0.1
        if tipo[1] == 'S':
            lista.append((tipo, s, meio, tam[s], ctg, d, round(100 * float(frac), 1)))
    print(tipo, total, ponta, total - ponta, sat, fora, sep='\t')
print('\neventos estruturais\ntipo\tscaffold\tposição\ttamanho_scaffold\tcontig\tdist_ponta_contig\t%satélite')
for x in sorted(lista, key=lambda x: (x[0], -x[3], x[2])):
    print(*x, sep='\t')
