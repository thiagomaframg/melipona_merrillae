#!/usr/bin/env python3
"""Menor apoio de leituras ONT (um alinhamento cobrindo posição ± F) e fração de satélite ao longo de um trecho.
Uso: python3 -I 73_cse_apoio.py <bam> <gff3> <scaffold> <ini> <fim> <bloco_pb>"""
import collections
import re
import subprocess
import sys

bam, gff, sc = sys.argv[1:4]
a, b, B = map(int, sys.argv[4:7])
F = 2000
out = subprocess.run(['samtools', 'view', '-F', '0x704', bam, f'{sc}:{a}-{b}'], capture_output=True, text=True,
                     check=True).stdout
iv = []
for l in out.splitlines():
    f = l.split('\t')
    s = int(f[3])
    e = s + sum(int(n) for n, o in re.findall(r'(\d+)([MIDNSHP=X])', f[5]) if o in 'MDN=X') - 1
    iv.append((s, e, int(f[4])))
sat = []
for l in open(gff):
    if l.startswith(sc + '\t'):
        f = l.split('\t')
        if 'class=Satellite' in f[8]:
            sat.append((int(f[3]), int(f[4])))
sat.sort()
cls = collections.Counter()
print('bloco_Mb\tatravessam_min(MAPQ>=0)\tatravessam_min(MAPQ>=20)\tpct_satelite')
for x in range(a, b, B):
    y = min(x + B, b)
    m0 = m20 = 10 ** 9
    for p in range(x, y, 500):
        c = [q for s, e, q in iv if s <= p - F and e >= p + F] if p + F <= b + F else []
        m0 = min(m0, len(c))
        m20 = min(m20, sum(q >= 20 for q in c))
    cov, fim = 0, x
    for s, e in sat:
        if e > fim and s < y:
            cov += min(e, y) - max(s, fim)
            fim = max(fim, min(e, y))
    print(f'{x / 1e6:.3f}\t{m0}\t{m20}\t{100 * max(cov, 0) / (y - x):.0f}')
