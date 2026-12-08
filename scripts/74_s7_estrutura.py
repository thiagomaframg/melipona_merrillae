#!/usr/bin/env python3
"""Estrutura (segmentos em coordenadas da leitura) das leituras ONT que tocam as junções do arranjo alternativo do
scaffold_7. Só leitura do BAM. Uso: python3 -I 74_s7_estrutura.py <bam>"""
import collections
import re
import statistics
import subprocess
import sys

CIG = re.compile(r'(\d+)([MIDNSHP=X])')
J = dict(a=17559912, b0=17568563, b1=17577301, c=17593714)


def seg(sc, pos, fita, cig, q):
    ops = [(int(n), o) for n, o in CIG.findall(cig)]
    ref = sum(n for n, o in ops if o in 'MDN=X')
    qal = sum(n for n, o in ops if o in 'MI=X')
    cl = ops[0][0] if ops[0][1] in 'SH' else 0
    cr = ops[-1][0] if ops[-1][1] in 'SH' else 0
    qi = cl if fita == '+' else cr
    return dict(sc=sc, s=pos, e=pos + ref - 1, fita=fita, q=int(q), qi=qi, qf=qi + qal, L=cl + qal + cr)


out = subprocess.run(['samtools', 'view', '-F', '0x704', sys.argv[1], 'scaffold_7:17540000-17620000'],
                     capture_output=True, text=True, check=True).stdout
reads = collections.defaultdict(dict)
for l in out.splitlines():
    f = l.split('\t')
    v = [seg(f[2], int(f[3]), '-' if int(f[1]) & 16 else '+', f[5], f[4])]
    for x in f[11:]:
        if x.startswith('SA:Z:'):
            for t in x[5:].split(';'):
                if t:
                    c, p, fita, cig, q, _ = t.split(',')
                    v.append(seg(c, int(p), fita, cig, q))
    for g in v:
        reads[f[0]][(g['sc'], g['s'], g['e'])] = g
vao = collections.defaultdict(list)
completas = []
for n, d in reads.items():
    s = sorted(d.values(), key=lambda g: g['qi'])
    tem = {}
    for x, y in zip(s, s[1:]):
        px = (x['sc'], x['e'] if x['fita'] == '+' else x['s'])
        py = (y['sc'], y['s'] if y['fita'] == '+' else y['e'])
        for nome, (u, v) in dict(J1=('a', 'b1'), J2=('b0', 'c')).items():
            for p, q in ((px, py), (py, px)):
                if p[0] == q[0] == 'scaffold_7' and abs(p[1] - J[u]) <= 300 and abs(q[1] - J[v]) <= 300:
                    vao[nome].append(y['qi'] - x['qf'])
                    tem[nome] = y['qi'] - x['qf']
    # J2 com trecho intermediário não alinhado ali: B (b0) e C (c) em segmentos não consecutivos
    ib = [i for i, g in enumerate(s) if g['sc'] == 'scaffold_7' and abs(g['s'] - J['b0']) <= 300]
    ic = [i for i, g in enumerate(s) if g['sc'] == 'scaffold_7' and abs(g['s'] - J['c']) <= 300]
    if 'J2' not in tem and ib and ic:
        i, k = sorted((ib[0], ic[0]))
        vao['J2_indireta'].append(s[k]['qi'] - s[i]['qf'])
    if 'J1' in tem and (ib and ic):
        completas.append((n, s))
for k, v in vao.items():
    print(f'{k}: {len(v)} leituras; vão na leitura entre os dois lados (pb; negativo = sobreposição): '
          f'mediana {statistics.median(v):.0f}, mínimo {min(v)}, máximo {max(v)}; valores {sorted(v)}')
print(f'\nleituras com J1 e os dois lados de J2: {len(completas)}')
for n, s in completas:
    print(f"## {n[:8]} ({s[0]['L']} pb)")
    for g in s:
        print(f"   leitura {g['qi']:>6}-{g['qf']:<6} -> {g['sc']}:{g['s']}-{g['e']} ({g['fita']}, q{g['q']})")
