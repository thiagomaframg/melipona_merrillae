#!/usr/bin/env python3
"""Arrays TRF no residuo (bases nao mascaradas pelos MmerSat).

Complementa a triagem das familias: o RepeatModeler mascara repeticoes em tandem (TRFMask)
antes do RECON, entao satelites de monomero curto podem nao virar familia.
Filtros do manuscrito do capixaba: periodo>=20, array>=1000 bp, copias>=5, identidade>=80%.
"""
from collections import defaultdict

W = '/home/thiagomafra/projetos/asf/seminigra'

seq, c = {}, None
for l in open(W + '/44_repeats_anotacao/pass1_v0/Mmer.fasta.masked'):
    if l[0] == '>':
        c = l[1:].split()[0]
        seq[c] = []
    else:
        seq[c].append(l.strip())
seq = {k: ''.join(v).upper() for k, v in seq.items()}
G = sum(len(s) for s in seq.values())
residual = sum(len(s) - s.count('N') for s in seq.values())


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def unmasked(c, iv):
    return sum(e - s - seq[c].count('N', s, e) for s, e in iv)


arrays = []
with open(W + '/43_satelites_busca/arrays_contigs.tsv') as fh:
    next(fh)
    for l in fh:
        f = l.rstrip().split('\t')
        c, _, win = f[0].partition('_sliding:')
        off = int(win.split('-')[0]) - 1 if win else 0
        s, e = off + int(f[1]) - 1, off + int(f[2])
        p, cp, m = int(f[3]), float(f[4]), float(f[5])
        if p >= 20 and e - s >= 1000 and cp >= 5 and m >= 80:
            u = e - s - seq[c].count('N', s, e)
            # array majoritariamente fora do que ja foi mascarado
            if u >= 0.5 * (e - s):
                arrays.append((p, c, s, e, f[8] if len(f) > 8 else ''))

allu = defaultdict(list)
for p, c, s, e, _ in arrays:
    allu[c].append((s, e))
tot = sum(unmasked(c, merge(v)) for c, v in allu.items())
print(f'genoma {G/1e6:.1f} Mb; residuo {residual/1e6:.1f} Mb')
print(f'arrays no residuo: {len(arrays)}; uniao {tot/1e6:.2f} Mb ({100*tot/G:.2f}% do genoma)')

# grupos de periodo proximos (+-3%), do mais abundante para o menos
byp = defaultdict(int)
for p, c, s, e, _ in arrays:
    byp[p] += e - s
done, groups = set(), []
for p in sorted(byp, key=byp.get, reverse=True):
    if p in done:
        continue
    g = [q for q in byp if q not in done and abs(q - p) <= max(2, 0.03 * p)]
    done.update(g)
    iv = defaultdict(list)
    n = 0
    longest = (0, '')
    for q, c, s, e, cons in arrays:
        if q in g:
            iv[c].append((s, e))
            n += 1
            if e - s > longest[0]:
                longest = (e - s, cons)
    bp = sum(unmasked(c, merge(v)) for c, v in iv.items())
    groups.append((bp, p, min(g), max(g), n, len(iv), longest[1]))
groups.sort(reverse=True)
with open('trf_residuo_periodos.tsv', 'w') as o, open('trf_residuo_top.fa', 'w') as fa:
    o.write('periodo\tmin\tmax\tarrays\tcontigs\tbp\tpct_genoma\n')
    for i, (bp, p, a, b, n, nc, cons) in enumerate(groups):
        o.write(f'{p}\t{a}\t{b}\t{n}\t{nc}\t{bp}\t{100*bp/G:.4f}\n')
        if i < 15 and cons:
            fa.write(f'>p{p}\n{cons}\n')
print('periodo\tfaixa\tarrays\tcontigs\tMb\t%genoma')
for bp, p, a, b, n, nc, _ in groups[:15]:
    print(f'{p}\t{a}-{b}\t{n}\t{nc}\t{bp/1e6:.3f}\t{100*bp/G:.3f}')
