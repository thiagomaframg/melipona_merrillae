#!/usr/bin/env python3
"""Posicao, identidade e vizinhanca das copias do elemento mitocondrial (rnd-5_family-468) nos contigs.
Rodar em 44_repeats_anotacao/triagem. Gera mito_loci.tsv."""
from collections import defaultdict

W = '/home/thiagomafra/projetos/asf/seminigra'
FAM = ('rnd-5_family-468', 'rnd-3_family-5')

L, c = {}, None
for l in open(W + '/41_hic_yahs_C/contigs.fa'):
    if l[0] == '>':
        c = l[1:].split()[0]
        L[c] = 0
    else:
        L[c] += len(l.strip())

iv = defaultdict(list)
for l in open('fam_vs_genome.tsv'):
    f = l.split('\t')
    if f[0] in FAM and int(f[3]) >= 200:
        s, e = sorted((int(f[6]), int(f[7])))
        iv[f[1]].append((s - 1, e, float(f[2]) * int(f[3]), int(f[3])))

sat = defaultdict(list)
with open(W + '/44_repeats_anotacao/pass1_v0/Mmer.fasta.out') as fh:
    for i, l in enumerate(fh):
        f = l.split()
        if i >= 3 and len(f) > 10 and 'MmerSat' in f[9]:
            sat[f[4]].append((int(f[5]) - 1, int(f[6])))

loci = []
for c, v in iv.items():
    cur = None
    for s, e, w, n in sorted(v):
        if cur and s <= cur[1] + 2000:
            cur[1] = max(cur[1], e)
            cur[2] += w
            cur[3] += n
        else:
            cur = [s, e, w, n]
            loci.append((c, cur))

with open('mito_loci.tsv', 'w') as o:
    o.write('contig\tini\tfim\tbp\tident\tdist_ponta\tsat_10kb_flancos\tcomp_contig\n')
    rows = []
    for c, (s, e, w, n) in loci:
        end = min(s, L[c] - e)
        fl = 0
        for a, b in ((max(0, s - 10000), s), (e, min(L[c], e + 10000))):
            fl += sum(max(0, min(b, y) - max(a, x)) for x, y in sat[c])
        span = (s - max(0, s - 10000)) + (min(L[c], e + 10000) - e)
        r = (c, s + 1, e, e - s, w / n, end, fl / span if span else 0, L[c])
        rows.append(r)
        o.write('\t'.join(f'{x:.2f}' if isinstance(x, float) else str(x) for x in r) + '\n')

full = [r for r in rows if r[3] >= 15000]
for nm, g in (('todos', rows), ('>=15 kb', full)):
    n = len(g)
    ids = sorted(r[4] for r in g)
    print(f'{nm}: {n} loci; identidade ao consenso p10/mediana/p90 = '
          f'{ids[n//10]:.1f}/{ids[n//2]:.1f}/{ids[9*n//10]:.1f}%')
    print(f'   a <=1 kb de uma ponta: {sum(r[5] <= 1000 for r in g)}; a <=50 kb: {sum(r[5] <= 50000 for r in g)}; '
          f'internos (>50 kb): {sum(r[5] > 50000 for r in g)}')
    print(f'   flancos de 10 kb majoritariamente satelite (>=50%): {sum(r[6] >= 0.5 for r in g)}; '
          f'sem satelite (<10%): {sum(r[6] < 0.1 for r in g)}')
per = defaultdict(int)
for r in rows:
    per[r[0]] += 1
top = sorted(per, key=per.get, reverse=True)[:6]
print('contigs com mais copias:', [(c, per[c], f'{L[c]/1e6:.1f} Mb') for c in top])
