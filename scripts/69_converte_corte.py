#!/usr/bin/env python3
"""Tira da anotação o trecho removido do fim de um contig (69_final/mapa_corte.tsv).

.out: anotações inteiramente no trecho saem; as que atravessam o corte são aparadas; "(left)" do contig é recalculado.
.align: saem os blocos que começam dentro do trecho (usados só para a divergência).
Uso: 69_converte_corte.py <pasta com passo1.out e passo2.out> <align passo 1> <align passo 2> <saída .out> <saída .align>
"""
import csv
import re
import sys
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
ent, al1, al2, sout, salign = map(Path, sys.argv[1:6])
corte = {r['contig']: int(r['tamanho_depois'])
         for r in csv.DictReader(open(P / '69_final/mapa_corte.tsv'), delimiter='\t')}
log = [f'novo tamanho: {corte}']

for nome in ('passo1', 'passo2'):
    lidas = fora = aparadas = no_contig = 0
    with open(ent / f'{nome}.out') as fh, open(sout / f'{nome}.out', 'w') as o:
        for i, l in enumerate(fh):
            f = l.split()
            if i < 3 or len(f) < 15:
                o.write(l)
                continue
            lidas += 1
            c = f[4]
            if c not in corte:
                o.write(l)
                continue
            ini, fim = int(f[5]), int(f[6])
            if ini > corte[c]:
                fora += 1
                continue
            if fim > corte[c]:
                fim = corte[c]
                aparadas += 1
            no_contig += 1
            f[6], f[7] = str(fim), f'({corte[c] - fim})'
            o.write('{:>6} {:>5} {:>4} {:>4}  {:<14} {:>10} {:>10} {:>12} {} {:<22} {:<22} {:>7} {:>7} {:>7} {:>7}{}\n'
                    .format(*f[:15], ' ' + f[15] if len(f) > 15 else ''))
    log.append(f'{nome}.out: {lidas} anotações; no contig cortado: {no_contig} mantidas ({aparadas} aparadas), '
               f'{fora} removidas')

cab = re.compile(r'^\d+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+(\S+)\s+(\d+)\s+(\d+)\s+\(')
for nome, path in (('passo1', al1), ('passo2', al2)):
    blocos = fora = 0
    manter = True
    with open(path) as fh, open(salign / f'{nome}.align', 'w') as o:
        for l in fh:
            if l[:1].isdigit():
                m = cab.match(l)
                assert m, l
                blocos += 1
                manter = not (m.group(1) in corte and int(m.group(2)) > corte[m.group(1)])
                fora += not manter
            if manter:
                o.write(l)
    log.append(f'{nome}.align: {blocos} blocos; {fora} removidos')

(sout / 'conversao_corte.txt').write_text('\n'.join(log) + '\n')
print('\n'.join(log))
