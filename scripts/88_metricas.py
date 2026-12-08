#!/usr/bin/env python3
"""Métricas das variantes de corte do purge_dups (88_purge_cortes/V*) contra a purga atual (60_purge).

Os pb removidos são medidos no que o get_seqs de fato tirou (pedaços de purged.fa localizados no contig
original), não nos intervalos do dups.bed: o get_seqs funde intervalos a menos de 10 kb entre si e das pontas.
Uso: 88_metricas.py V0 V1 ...   -> 88_purge_cortes/metricas.tsv
"""
import glob
import json
import os
import re
import sys

P = os.path.expanduser('~/projetos/asf/seminigra')
IN = P + '/60_purge/C_hc62_nhap6_s040'
O = P + '/88_purge_cortes'
FA = P + '/57_hifiasm_porechop/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.fa'
CLASSES = ['JUNK', 'HIGHCOV', 'HAPLOTIG', 'REPEAT', 'OVLP']


def fasta(fn):
    nome, s = None, []
    for ln in open(fn):
        if ln[0] == '>':
            if nome:
                yield nome, ''.join(s)
            nome, s = ln[1:].split()[0], []
        else:
            s.append(ln.rstrip())
    if nome:
        yield nome, ''.join(s)


def n50(v):
    v = sorted(v, reverse=True)
    meio, a = sum(v) / 2, 0
    for x in v:
        a += x
        if a >= meio:
            return x


def merge(iv):
    r = []
    for s, e in sorted(iv):
        if r and s <= r[-1][1]:
            r[-1][1] = max(r[-1][1], e)
        else:
            r.append([s, e])
    return r


def inter(a, b):
    """pb em comum entre dois dicts contig -> intervalos já fundidos."""
    tot = 0
    for c in a:
        x, y = a[c], b.get(c, [])
        i = j = 0
        while i < len(x) and j < len(y):
            tot += max(0, min(x[i][1], y[j][1]) - max(x[i][0], y[j][0]))
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
    return tot


def total(a):
    return sum(e - s for v in a.values() for s, e in v)


orig = dict(fasta(FA))
assert not any('N' in s for s in orig.values())

sat = {}
for ln in open(IN + '/satellite_regions.bed'):
    c, s, e = ln.split('\t')[:3]
    sat.setdefault(c, []).append((int(s), int(e)))
sat = {c: merge(v) for c, v in sat.items()}


def avalia(d):
    tam, jun, mant = [], 0, {}
    for nome, s in fasta(d + '/purged.fa'):
        tam.append(len(s))
        gaps = re.findall('N+', s)
        assert all(len(g) == 23 for g in gaps), (nome, set(map(len, gaps)))
        jun += len(gaps)
        pos = 0
        for peca in re.split('N+', s):
            i = orig[nome].find(peca, pos)
            assert i >= 0, (d, nome)
            mant.setdefault(nome, []).append((i, i + len(peca)))
            pos = i + len(peca)
    rem = {}
    for c, s in orig.items():
        p, fora = 0, []
        for a, b in mant.get(c, []):
            if a > p:
                fora.append([p, a])
            p = b
        if p < len(s):
            fora.append([p, len(s)])
        if fora:
            rem[c] = fora
    cl = dict.fromkeys(CLASSES, 0)
    nl = dict.fromkeys(CLASSES, 0)
    for ln in open(d + '/dups.bed'):
        f = ln.rstrip('\n').split('\t')
        s, e, k = int(f[1]), int(f[2]), f[3]
        cl[k] = cl.get(k, 0) + e - s + (1 if k in ('JUNK', 'HIGHCOV') else 0)
        nl[k] = nl.get(k, 0) + 1
    hap = [len(s) for _, s in fasta(d + '/hap.fa')]
    return dict(tam=sum(tam), n=len(tam), n50=n50(tam), hap=sum(hap), nhap=len(hap), junc=jun,
                rem=rem, remtot=total(rem), remsat=inter(rem, sat), cl=cl, nl=nl)


def busco(d):
    if os.path.exists(d + '/busco_reaproveitado.txt'):
        b = open(d + '/busco_reaproveitado.txt').read().strip()
    else:
        b = d + '/busco'
    j = glob.glob(b + '/purged_hym12/short_summary*.json')
    if not j:
        return None
    return json.load(open(j[0]))['results']


ref = avalia(IN)
ref_b = busco(IN)
linhas = []
for v in sys.argv[1:]:
    d = O + '/' + v
    r = avalia(d)
    b = busco(d)
    cuts = open(d + '/cutoffs').read().split()
    com = inter(r['rem'], ref['rem'])
    dif = 100 * (r['tam'] - ref['tam']) / ref['tam']
    pa, pv = 100 * com / ref['remtot'], 100 * com / r['remtot']
    l = [('variante', v), ('cutoffs', ' '.join(cuts)), ('low_transicao_high', '%s/%s/%s' % (cuts[0], cuts[3], cuts[5])),
         ('purged_pb', r['tam']), ('dif_tamanho_pct', '%.3f' % dif), ('contigs', r['n']), ('N50', r['n50']),
         ('hap_pb', r['hap']), ('hap_seqs', r['nhap'])]
    for k in CLASSES:
        l.append(('dups_%s_pb' % k, r['cl'][k]))
        l.append(('dups_%s_n' % k, r['nl'][k]))
    l += [('removido_pb', r['remtot']), ('removido_em_satelite_pb', r['remsat']), ('juncoes_23N', r['junc']),
          ('comum_com_atual_pb', com), ('pct_do_removido_atual', '%.2f' % pa), ('pct_do_removido_variante', '%.2f' % pv)]
    if b:
        l += [('BUSCO_C', b['Complete percentage']), ('BUSCO_S', b['Single copy percentage']),
              ('BUSCO_D', b['Multi copy percentage']), ('BUSCO_F', b['Fragmented percentage']),
              ('BUSCO_M', b['Missing percentage']), ('BUSCO_C_n', b['Complete BUSCOs']),
              ('BUSCO_D_n', b['Multi copy BUSCOs']), ('BUSCO_M_n', b['Missing BUSCOs'])]
        ok = (abs(dif) < 1 and b['Complete percentage'] == ref_b['Complete percentage']
              and abs(b['Multi copy percentage'] - ref_b['Multi copy percentage']) <= 0.2 + 1e-9
              and pa >= 95 and pv >= 95)
        l.append(('equivalente', 'sim' if ok else 'NAO'))
    else:
        l += [(k, 'pendente') for k in ('BUSCO_C', 'BUSCO_S', 'BUSCO_D', 'BUSCO_F', 'BUSCO_M', 'BUSCO_C_n',
                                         'BUSCO_D_n', 'BUSCO_M_n', 'equivalente')]
    linhas.append(l)

with open(O + '/metricas.tsv', 'w') as fo:
    fo.write('metrica\t' + '\t'.join(dict(l)['variante'] for l in linhas) + '\n')
    for i, (k, _) in enumerate(linhas[0]):
        if k != 'variante':
            fo.write(k + '\t' + '\t'.join(str(l[i][1]) for l in linhas) + '\n')
print(open(O + '/metricas.tsv').read())
