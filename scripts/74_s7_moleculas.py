#!/usr/bin/env python3
"""Quantas moléculas únicas atravessam cada combinação de junções em cada versão do scaffold_7: um mesmo alinhamento
cobrindo da primeira à última junção, com 500 pb de folga de cada lado e sem indel >= 1 kb.
Uso: python3 -I 74_s7_moleculas.py"""
import os
import re
import subprocess

W = os.path.expanduser('~/projetos/asf/seminigra/74_teste_s7')
A = 17559912
TRECHOS = {
    'montado': [('A - Gypsy - B direto', A, 17568563), ('Gypsy - B direto - Gypsy', 17568563, 17577301),
                ('B direto - Gypsy - Gypsy - C', 17577301, 17593714), ('Gypsy - Gypsy - C', 17585952, 17593714)],
    'alternativo': [('A - B invertido (sem Gypsy)', A, A), ('B invertido - C (sem Gypsy)', A + 8735, A + 8735),
                    ('A - B invertido - C', A, A + 8735)],
    'alternativo2': [('A - Gypsy - B invertido', A, A + 8651), ('Gypsy - B invertido - C', A + 8651, A + 17390),
                     ('A - Gypsy - B invertido - C', A, A + 17390)],
}
for nome, lista in TRECHOS.items():
    out = subprocess.run(['samtools', 'view', '-F', '0x104', f'{W}/{nome}.bam', 'scaffold_7:17540000-17620000'],
                         capture_output=True, text=True, check=True).stdout
    al = []
    for l in out.splitlines():
        f = l.split('\t')
        p = s = int(f[3])
        grandes = []
        for n, o in re.findall(r'(\d+)([MIDNSHP=X])', f[5]):
            n = int(n)
            if o in 'ID' and n >= 1000:
                grandes.append((p, p + (n if o == 'D' else 0)))
            if o in 'MDN=X':
                p += n
        al.append((f[0], s, p - 1, grandes))
    print(f'== {nome}')
    for rot, x, y in lista:
        r = {n for n, s, e, g in al
             if s <= x - 500 and e >= y + 500 and not any(a <= y + 500 and b >= x - 500 for a, b in g)}
        comprimento = y - x + 1000
        print(f'  {rot:36s} {len(r):3d} moléculas (exige alinhar >= {comprimento / 1000:.1f} kb)')
