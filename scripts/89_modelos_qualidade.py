#!/usr/bin/env python3
"""Major correction, premature stop, frameshift e parciais: calibra as definições no GFF3 bruto do EGAPx
(têm de reproduzir stats/feature_counts.txt) e aplica ao GFF3 final (filtro_v3).
Rodar na raiz do projeto."""
import collections
import re

ARQ = {'bruto_EGAPx': '80_anotacao/egapx/out_run/complete.genomic.gff',
       'final_v3': '80_anotacao/filtro_v3/Mmer_egapx_v3.gff3'}
res = {}
for rot, fn in ARQ.items():
    feats = []
    for l in open(fn):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or l[0] == '#':
            continue
        a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        feats.append((f[0], f[2], a))
    pai = {a['ID']: a.get('Parent') for _, _, a in feats if 'ID' in a}
    biot = {a['ID']: a.get('gene_biotype') for _, t, a in feats if t in ('gene', 'pseudogene')}

    def gene(a):
        x = a.get('Parent') or a.get('ID')
        while pai.get(x):
            x = pai[x]
        return x

    s = collections.defaultdict(set)
    for seq, t, a in feats:
        if seq.startswith('Mmer_mt') or t not in ('gene', 'mRNA', 'CDS'):
            continue
        g = gene(a)
        if biot.get(g) != 'protein_coding':
            continue
        s['codificantes'].add(g)
        nota = a.get('Note', '')
        if a.get('exception') == 'low-quality sequence region':
            if t == 'mRNA':
                s['major_correction_mRNA'].add(g)
            if t == 'CDS':
                s['qualquer_ajuste_CDS'].add(g)
        if t == 'CDS' and 'genomic stop codon' in nota:
            s['premature_stop'].add(g)
        if t == 'CDS' and re.search(r'insertion|deletion', nota):
            s['indel_CDS'].add(g)
        if t == 'mRNA' and re.search(r'insertion|deletion', nota):
            s['frameshift_mRNA'].add(g)
        if a.get('partial') == 'true':
            s['parciais'].add(g)
    res[rot] = s
chaves = ['codificantes', 'major_correction_mRNA', 'premature_stop', 'frameshift_mRNA', 'indel_CDS',
          'qualquer_ajuste_CDS', 'parciais']
print('medida\t' + '\t'.join(res))
for k in chaves:
    print(k + '\t' + '\t'.join(str(len(res[r][k])) for r in res))
b, f = res['bruto_EGAPx'], res['final_v3']
print('\n# saídas do bruto para o final (genes que deixaram de contar)')
for k in chaves[1:]:
    print(k, 'saíram', len(b[k] - f[k]), 'entraram', len(f[k] - b[k]))
