#!/usr/bin/env python3
"""Ajusta os nomes de isoformas do GFF3 do depósito (não mexe em coordenadas nem IDs):
1. tira o sufixo -T<n> do atributo product (mRNA, éxon e CDS), de modo que isoformas com a mesma CDS fiquem com o
   mesmo nome e as com CDS diferentes continuem distintas (conferido aqui; o script para se não for assim);
2. acrescenta a nota "alternatively spliced" aos mRNA e CDS de genes com 2 ou mais mRNA; quando mais de um mRNA tem a
   mesma CDS, a nota identifica a variante ("transcript variant N; alternatively spliced").
Uso: 83_nomes_isoformas.py entrada.gff3 saida.gff3
"""
import collections
import os
import re
import sys

src, dst = sys.argv[1:3]
if os.path.abspath(src) == os.path.abspath(dst):
    sys.exit('entrada e saída são o mesmo arquivo')

SUF = re.compile(r'-T\d+$')


def attrs(col):
    return dict(x.split('=', 1) for x in col.split(';') if '=' in x)


mrnas = collections.defaultdict(list)   # gene -> mRNAs, na ordem do arquivo
cds = collections.defaultdict(list)     # mRNA -> intervalos da CDS
name = {}                               # mRNA -> produto da CDS sem sufixo
with open(src) as fh:
    for ln in fh:
        if ln.startswith('#'):
            continue
        f = ln.rstrip('\n').split('\t')
        a = attrs(f[8])
        if f[2] == 'mRNA':
            mrnas[a['Parent']].append(a['ID'])
        elif f[2] == 'CDS':
            cds[a['Parent']].append((f[0], f[6], int(f[3]), int(f[4]), f[7]))
            name[a['Parent']] = SUF.sub('', a.get('product', ''))

note_mrna, note_cds = {}, {}
for gene, txs in mrnas.items():
    txs = [t for t in txs if t in cds]   # mRNA de pseudogene não tem CDS
    by_cds, by_name = collections.defaultdict(set), collections.defaultdict(set)
    groups = collections.Counter()
    for t in txs:
        key = tuple(sorted(cds[t]))
        by_cds[key].add(name[t])
        by_name[name[t]].add(key)
        groups[key] += 1
    if any(len(v) > 1 for v in by_cds.values()) or any(len(v) > 1 for v in by_name.values()):
        sys.exit(f'{gene}: sem o sufixo, nomes e CDS não correspondem um a um')
    if len(txs) < 2:
        continue
    for n, t in enumerate(txs, 1):
        if groups[tuple(sorted(cds[t]))] > 1:
            note_mrna[t] = f'transcript variant {n}%3B alternatively spliced'
            note_cds[t] = f'encoded by transcript variant {n}%3B alternatively spliced'
        else:
            note_mrna[t] = note_cds[t] = 'alternatively spliced'


def add_note(col, text):
    if re.search(r'(^|;)Note=', col):
        return re.sub(r'(^|;)(Note=[^;]*)', lambda m: f'{m.group(1)}{m.group(2)},{text}', col, count=1)
    return f'{col};Note={text}'


n = collections.Counter()
with open(src) as fi, open(dst, 'w') as fo:
    for ln in fi:
        if ln.startswith('#'):
            fo.write(ln)
            continue
        f = ln.rstrip('\n').split('\t')
        a = attrs(f[8])
        if 'product' in a and SUF.search(a['product']):
            f[8] = f[8].replace(f"product={a['product']}", f"product={SUF.sub('', a['product'])}", 1)
            n[f'sufixo_{f[2]}'] += 1
        text = None
        if f[2] == 'mRNA':
            text = note_mrna.get(a['ID'])
        elif f[2] == 'CDS':
            text = note_cds.get(a['Parent'])
        if text:
            f[8] = add_note(f[8], text)
            n[f'nota_{f[2]}'] += 1
        fo.write('\t'.join(f) + '\n')
print(dict(n))
print('genes com 2+ mRNA codificantes:', sum(sum(t in cds for t in v) > 1 for v in mrnas.values()))
