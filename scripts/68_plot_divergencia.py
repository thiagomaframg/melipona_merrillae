#!/usr/bin/env python3
"""Figura da paisagem de divergência: (a) satélites MmerSat01/02; (b) demais categorias, empilhadas.
Lê tabelas/passo1.divsum e tabelas/passo2_reclass.divsum; grava figura (PNG/PDF) e os dados em TSV."""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

T = '/home/thiagomafra/projetos/asf/seminigra/63_repeats/final64/tabelas'
G = sum(int(l.split('\t')[1]) for l in open('/home/thiagomafra/projetos/asf/seminigra/65_hic_yahs/contigs.fa.fai'))
assert G == 871044472, G
XMAX = 45


def cobertura(path):
    linhas = open(path).read().split('\n')
    i = next(k for k, l in enumerate(linhas) if l.startswith('Coverage for each repeat class'))
    nomes = linhas[i + 1].split()[1:]
    d = {n: [0] * 71 for n in nomes}
    for l in linhas[i + 2:]:
        f = l.split()
        if not f:
            continue
        for n, v in zip(nomes, f[1:]):
            d[n][int(f[0])] += int(v)
    return d


p1, p2 = cobertura(T + '/passo1.divsum'), cobertura(T + '/passo2_reclass.divsum')

# (b): ordem fixa de baixo para cima; cores nos slots 3-8 da paleta + cinza para não classificados
GRUPOS = [
    ('Transposons de DNA', '#1baf7a', lambda c: c.split('/')[0] == 'DNA'),
    ('LTR', '#eda100', lambda c: c.split('/')[0] == 'LTR'),
    ('LINE', '#e87ba4', lambda c: c.split('/')[0] == 'LINE'),
    ('SINE e rolling circle', '#008300', lambda c: c.split('/')[0] in ('SINE', 'RC')),
    ('Origem mitocondrial (NUMT)', '#6250d6', lambda c: c.startswith('Mitochondrial')),
    ('Intra-array (satélite)', '#e34948', lambda c: c == 'IntraArray'),
    ('Não classificados', '#a8a7a2', lambda c: c == 'Unknown'),
]
x = list(range(XMAX + 1))
sat = {n: [100 * v / G for v in p1[f'Satellite/{n}'][:XMAX + 1]] for n in ('MmerSat01', 'MmerSat02')}
outros = {nome: [100 * sum(p2[c][k] for c in p2 if f(c)) / G for k in x] for nome, _, f in GRUPOS}

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#c3c2b7', 'axes.labelcolor': '#0b0b0b',
                     'xtick.color': '#52514e', 'ytick.color': '#52514e', 'pdf.fonttype': 42})
fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 6.4), sharex=True, facecolor='#fcfcfb')
for ax in (a, b):
    ax.set_facecolor('#fcfcfb')
    ax.spines[['top', 'right']].set_visible(False)
    ax.yaxis.grid(True, color='#e6e5df', linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_ylabel('% do genoma')
for nome, cor in (('MmerSat01', '#2a78d6'), ('MmerSat02', '#eb6834')):
    a.plot(x, sat[nome], color=cor, linewidth=2, label=nome)
a.set_title('a) Satélites principais (biblioteca de satélites)', loc='left', fontsize=10)
a.legend(frameon=False, loc='upper right')
base = [0] * len(x)
for nome, cor, _ in GRUPOS:
    b.bar(x, outros[nome], bottom=base, width=0.85, color=cor, label=nome, linewidth=0)
    base = [s + v for s, v in zip(base, outros[nome])]
b.set_title('b) Demais categorias (RepeatMasker, passo 2)', loc='left', fontsize=10)
b.legend(frameon=False, loc='upper right', fontsize=8)
b.set_xlabel('Divergência de Kimura em relação ao consenso (%)')
b.set_xlim(-0.8, XMAX + 0.5)
fig.tight_layout()
fig.savefig(T + '/paisagem_divergencia.png', dpi=300)
fig.savefig(T + '/paisagem_divergencia.pdf')

with open(T + '/paisagem_divergencia.tsv', 'w') as o:
    cols = list(sat) + list(outros)
    o.write('kimura\t' + '\t'.join(cols) + '\n')
    for k in x:
        o.write(f'{k}\t' + '\t'.join(f'{(sat | outros)[c][k]:.4f}' for c in cols) + '\n')

usados = {c for c in p2 for _, _, f in GRUPOS if f(c)}
fora = {c: sum(v) for c, v in p2.items() if c not in usados}
print('classes do passo 2 fora do painel b (pb):', fora)
for c in list(sat) + list(outros):
    v = (sat | outros)[c]
    print(f'{c:30s} total {sum(v):7.3f}%  pico em {v.index(max(v))}%')
