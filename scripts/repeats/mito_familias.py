#!/usr/bin/env python3
"""Famílias do RepeatModeler de origem mitocondrial (rodar em 44_repeats_anotacao/triagem_final).

Por família:
  cons_mito   fração do consenso alinhada ao mtDNA (M. merrillae v4 + M. scutellaris), blastn e<=1e-5
  cons_rev    o mesmo contra as referências invertidas (controle negativo)
  peg_mito    fração da pegada genômica sobre regiões similares ao mtDNA (id>=80%, >=50 pb)
Gera fam_mito.tsv.
"""
from collections import defaultdict


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def total(iv):
    return sum(e - s for s, e in iv)


def inter(a, b):
    i = j = n = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if e > s:
            n += e - s
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


lens, cur = {}, None
for l in open('consensi.fa'):
    if l[0] == '>':
        cur = l[1:].strip()
        lens[cur] = 0
    else:
        lens[cur] += len(l.strip())
cls = dict(l.rstrip('\n').split('\t') for l in open('classes.tsv'))


def cons_cov(path):
    iv, ident = defaultdict(list), defaultdict(lambda: [0.0, 0])
    for l in open(path):
        f = l.split('\t')
        a, b = sorted((int(f[4]), int(f[5])))
        iv[f[0]].append((a - 1, b))
        ident[f[0]][0] += float(f[2]) * int(f[3])
        ident[f[0]][1] += int(f[3])
    return ({q: total(merge(v)) / lens[q] for q, v in iv.items()},
            {q: w / n for q, (w, n) in ident.items()})


fwd, fid = cons_cov('fam_vs_mito.tsv')
rev, _ = cons_cov('fam_vs_mito_rev.tsv')


def regions(path):
    iv = defaultdict(list)
    for l in open(path):
        f = l.split('\t')
        if int(f[3]) >= 50:
            a, b = sorted((int(f[6]), int(f[7])))
            iv[f[1]].append((a - 1, b))
    return {c: merge(v) for c, v in iv.items()}


mito = regions('mito_vs_genome.tsv')
ctrl = regions('mito_vs_genome_rev.tsv')
print(f'genoma similar ao mtDNA (id>=80%, >=50 pb): {sum(map(total, mito.values()))/1e6:.3f} Mb; '
      f'controle invertido: {sum(map(total, ctrl.values()))/1e3:.1f} kb')
with open('mito_regioes.bed', 'w') as o:
    for c in sorted(mito):
        for s, e in mito[c]:
            o.write(f'{c}\t{s}\t{e}\n')

hits = defaultdict(lambda: defaultdict(list))
for l in open('fam_vs_genome.tsv'):
    f = l.rstrip().split('\t')
    q, ln = f[0], int(f[3])
    if ln < min(50, 0.8 * lens[q]):
        continue
    s, e = sorted((int(f[6]), int(f[7])))
    hits[q][f[1]].append((s - 1, e))

rows = []
for q, n in lens.items():
    fp = ov = 0
    for c, v in hits.get(q, {}).items():
        m = merge(v)
        fp += total(m)
        ov += inter(m, mito.get(c, []))
    rows.append((q, cls[q], n, fp, fwd.get(q, 0), rev.get(q, 0), fid.get(q, 0), ov / fp if fp else 0))

rows.sort(key=lambda r: -r[3])
with open('fam_mito.tsv', 'w') as o:
    o.write('fam\tclasse_rm\tlen\tpegada\tcons_mito\tcons_rev\tident_mito\tpeg_mito\n')
    for r in rows:
        o.write('\t'.join(f'{x:.3f}' if isinstance(x, float) else str(x) for x in r) + '\n')

print('famílias com cons_mito>=0.1 ou peg_mito>=0.3:')
print('fam\tclasse\tlen\tpegada\tcons_mito\tcons_rev\tident\tpeg_mito')
for r in rows:
    if r[4] >= 0.1 or r[7] >= 0.3:
        print(f'{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.2f}\t{r[5]:.2f}\t{r[6]:.1f}\t{r[7]:.2f}')
