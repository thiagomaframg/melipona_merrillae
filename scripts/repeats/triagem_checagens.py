#!/usr/bin/env python3
"""Checagens da triagem (rodar em 44_repeats_anotacao/triagem, apos triagem_satelites.py)."""
import subprocess
from collections import Counter, defaultdict

W = '/home/thiagomafra/projetos/asf/seminigra'
F = '6 qseqid sseqid pident length qstart qend sstart send evalue qlen'


def fasta(p):
    d, c = {}, None
    for l in open(p):
        if l[0] == '>':
            c = l[1:].split()[0]
            d[c] = []
        else:
            d[c].append(l.strip())
    return {k: ''.join(v).upper() for k, v in d.items()}


def merge(iv, d=0):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + d:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


cons = fasta('consensi_r1-5.fa')

# 1. HOR de 395 pb: consenso TRF do maior array de periodo 395, comparado ao Sat196 e as familias intra-array
best = (0, '')
with open(W + '/43_satelites_busca/arrays_contigs.tsv') as fh:
    next(fh)
    for l in fh:
        f = l.rstrip().split('\t')
        if f[3] == '395' and float(f[5]) >= 85:
            ln = int(f[2]) - int(f[1])
            if ln > best[0]:
                best = (ln, f[8])
hor = best[1]
open('hor395.fa', 'w').write(f'>hor395\n{hor}{hor}\n')
sat196 = fasta(W + '/44_repeats_anotacao/lib/MmerSat02-196.fa')
open('sat196.tmp.fa', 'w').write('>sat196\n' + list(sat196.values())[0] + '\n')
rows = [l.split('\t') for l in open('triagem_familias.tsv').read().split('\n')[1:] if l]
intra = [r for r in rows if r[-1] == 'intra_array']
short = [r for r in intra if int(r[1]) <= 100]
print(f'intra_array: {len(intra)} familias; {len(short)} com consenso <=100 pb; '
      f'mediana {sorted(int(r[1]) for r in intra)[len(intra)//2]} pb')
open('intra.tmp.fa', 'w').write(''.join(f'>{r[0]}\n{cons[r[0]]}\n' for r in intra))


def blast(q, s, extra=()):
    r = subprocess.run(['blastn', '-task', 'blastn', '-query', q, '-subject', s, '-outfmt', F,
                        '-dust', 'no', *extra], capture_output=True, text=True, check=True)
    return [l.split('\t') for l in r.stdout.split('\n') if l]


print(f'HOR 395: consenso de {len(hor)} pb (array de {best[0]} pb)')
cov = []
for h in blast('sat196.tmp.fa', 'hor395.fa', ('-evalue', '1e-5')):
    s, e = sorted((int(h[6]), int(h[7])))
    print(f'  Sat196 {h[4]}-{h[5]} -> HOR {s}-{e}  {float(h[2]):.1f}%')
    for a in range(s - 1, e):
        cov.append(a % len(hor))
unc = sorted(set(range(len(hor))) - set(cov))
segs = merge([(i, i + 1) for i in unc])
print('  posicoes do HOR sem Sat196:', [(a + 1, b) for a, b in segs])
inseg, hitfam = Counter(), set()
for h in blast('intra.tmp.fa', 'hor395.fa', ('-evalue', '1e-3', '-word_size', '7')):
    if int(h[3]) < 0.6 * int(h[9]) or h[0] in hitfam:
        continue
    hitfam.add(h[0])
    s, e = sorted((int(h[6]), int(h[7])))
    fr = sum((a % len(hor)) in set(unc) for a in range(s - 1, e)) / (e - s + 1)
    inseg['>=50% no segmento sem Sat196' if fr >= 0.5 else 'em outra parte'] += 1
print(f'  familias intra-array que alinham ao HOR (>=60% do consenso): {len(hitfam)}/{len(intra)}; {dict(inseg)}')

# 2. elemento grande: distribuicao no genoma
loci = defaultdict(list)
for l in open('fam_vs_genome.tsv'):
    f = l.split('\t')
    if f[0] in ('rnd-5_family-468', 'rnd-3_family-5') and int(f[3]) >= 200:
        loci[f[1]].append(tuple(sorted((int(f[6]), int(f[7])))))
sizes = []
per = {}
for c, v in loci.items():
    m = merge(v, 2000)
    per[c] = sum(e - s for s, e in m)
    sizes += [e - s for s, e in m]
sizes.sort()
n = len(sizes)
tot = sum(sizes)
print(f'elemento 19 kb: {len(loci)} contigs, {n} loci (lacuna<=2 kb), {tot/1e6:.1f} Mb; '
      f'mediana {sizes[n//2]} pb, p90 {sizes[int(n*.9)]} pb, max {sizes[-1]} pb; '
      f'loci>=15 kb: {sum(s >= 15000 for s in sizes)}')
top = sorted(per.values(), reverse=True)
print(f'  10 contigs com mais cobertura somam {100*sum(top[:10])/tot:.0f}%')
for k in ('rnd-5_family-468', 'rnd-3_family-5', 'rnd-1_family-43'):
    s = cons[k]
    print(f'  {k}: {len(s)} pb, GC {100*(s.count("G")+s.count("C"))/len(s):.1f}%')

# 3. satelites menores do residuo: relacao entre periodos
top = fasta('trf_residuo_top.fa')
sel = [k for k in ('p115', 'p145', 'p352', 'p237', 'p291', 'p467', 'p437', 'p227') if k in top]
open('menores.tmp.fa', 'w').write(''.join(f'>{k}\n{top[k]*max(2, 1000//len(top[k]))}\n' for k in sel))
pair = defaultdict(list)
idn = {}
for h in blast('menores.tmp.fa', 'menores.tmp.fa', ('-evalue', '1e-8',)):
    if h[0] != h[1]:
        pair[(h[0], h[1])].append(tuple(sorted((int(h[4]) - 1, int(h[5])))))
        idn.setdefault((h[0], h[1]), float(h[2]))
print('semelhanca entre consensos menores (>=50% de cobertura):')
for (a, b), v in sorted(pair.items()):
    c = sum(e - s for s, e in merge(v)) / int(len(top[a]) * max(2, 1000 // len(top[a])))
    if c >= 0.5:
        print(f'  {a} ~ {b}: cobertura {100*c:.0f}%, melhor hit {idn[(a, b)]:.0f}%')
hs = blast('menores.tmp.fa', W + '/44_repeats_anotacao/lib/MmerSats_v0.fa', ('-evalue', '1e-5',))
print('  semelhanca com MmerSat01/02:', sorted({(h[0], h[1].split('#')[0], h[3], h[2][:4]) for h in hs}) or 'nenhuma')
