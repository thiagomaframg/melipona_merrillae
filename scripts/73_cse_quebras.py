#!/usr/bin/env python3
"""Agrupa os pontos de corte das leituras ONT numa região e diz para onde vai o resto de cada leitura.
Uso: python3 -I 73_cse_quebras.py <bam> <scaffold> <ini> <fim> [min_leituras]
Para cada alinhamento com >= 500 pb cortados numa ponta, o parceiro é o outro alinhamento da mesma leitura que vem em
seguida nas coordenadas da leitura (a <= 1 kb). Junção = ponto,lado -> ponto,lado ('E' = a sequência retida fica à
esquerda do ponto; 'D' = fica à direita)."""
import collections
import re
import subprocess
import sys

CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def aln(sc, pos, fita, cigar, q):
    ops = [(int(n), o) for n, o in CIG.findall(cigar)]
    ref = sum(n for n, o in ops if o in 'MDN=X')
    qal = sum(n for n, o in ops if o in 'MI=X')
    cl = ops[0][0] if ops[0][1] in 'SH' else 0
    cr = ops[-1][0] if ops[-1][1] in 'SH' else 0
    ini = cl if fita == '+' else cr                    # início no sentido original da leitura
    return dict(sc=sc, s=pos, e=pos + ref - 1, fita=fita, q=q, qi=ini, qf=ini + qal)


bam, sc, a, b = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
MIN = int(sys.argv[5]) if len(sys.argv) > 5 else 5
out = subprocess.run(['samtools', 'view', '-F', '0x704', bam, f'{sc}:{a}-{b}'], capture_output=True, text=True,
                     check=True).stdout
reads = collections.defaultdict(dict)
for l in out.splitlines():
    f = l.split('\t')
    segs = [aln(f[2], int(f[3]), '-' if int(f[1]) & 16 else '+', f[5], int(f[4]))]
    for x in f[11:]:
        if x.startswith('SA:Z:'):
            for t in x[5:].split(';'):
                if t:
                    c, p, fita, cig, q, _ = t.split(',')
                    segs.append(aln(c, int(p), fita, cig, int(q)))
    for g in segs:
        reads[f[0]][(g['sc'], g['s'], g['e'], g['fita'])] = g
junc = []
for nome, d in reads.items():
    s = sorted(d.values(), key=lambda g: g['qi'])
    for x, y in zip(s, s[1:]):
        if abs(y['qi'] - x['qf']) > 1000:
            continue
        # x sai da referência no fim (na leitura); y entra no começo
        px, lx = (x['e'], 'E') if x['fita'] == '+' else (x['s'], 'D')
        py, ly = (y['s'], 'D') if y['fita'] == '+' else (y['e'], 'E')
        p, r = (x['sc'], px, lx), (y['sc'], py, ly)
        p, r = sorted((p, r))
        junc.append((p, r, nome))
grupos = []                       # junta junções com as duas pontas a <= 300 pb
for p, r, nome in sorted(junc):
    for g in grupos:
        if (g['p'][0], g['p'][2], g['r'][0], g['r'][2]) == (p[0], p[2], r[0], r[2]) and \
                abs(g['p'][1] - p[1]) <= 300 and abs(g['r'][1] - r[1]) <= 300:
            g['n'].add(nome)
            break
    else:
        grupos.append(dict(p=p, r=r, n={nome}))
dentro = lambda x: x[0] == sc and a <= x[1] <= b
print(f'junções com >= {MIN} leituras e ao menos uma ponta em {sc}:{a}-{b}')
for g in sorted(grupos, key=lambda g: -len(g['n'])):
    if len(g['n']) >= MIN and (dentro(g['p']) or dentro(g['r'])):
        print(f"  {len(g['n']):4d}  {g['p'][0]}:{g['p'][1]} {g['p'][2]}  <->  {g['r'][0]}:{g['r'][1]} {g['r'][2]}")
