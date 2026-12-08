#!/usr/bin/env python3
"""Leva os .out do RepeatMasker (feitos em 62_sem_organela) para as coordenadas dos contigs finais (64_pontas_cortadas).

Só dois contigs mudam (começo cortado; deslocamentos lidos de 64_pontas_cortadas/mapa.tsv). Anotações inteiramente
no trecho cortado saem; as que atravessam o corte são aparadas no começo (coordenadas no consenso não são ajustadas).
Saídas em 63_repeats/final64: passo1.out, passo2.out, conversao_pontas.txt. As entradas não são alteradas.
Uso: python3 -I -B scripts/68_converte_pontas.py
"""
import csv
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
W = P / '63_repeats'
OUT = W / 'final64'


def fasta(path):
    n, s = None, []
    for l in open(path):
        if l[0] == '>':
            if n:
                yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else:
            s.append(l.strip())
    yield n, ''.join(s)


corte = {r['contig']: int(r['removido_do_comeco'])
         for r in csv.DictReader(open(P / '64_pontas_cortadas/mapa.tsv'), delimiter='\t')}
a = dict(fasta(P / '62_sem_organela/contigs.fa'))
b = dict(fasta(P / '64_pontas_cortadas/contigs.fa'))
assert a.keys() == b.keys()
for n in a:
    assert b[n] == a[n][corte.get(n, 0):], n

OUT.mkdir(exist_ok=True)
log = [f'contigs conferidos: {len(b)}; pb: {sum(map(len, b.values()))}; cortes: {corte}']
for nome, ent in (('passo1', W / 'pass1/Mmer.fasta.out'),
                  ('passo2', W / 'pass2/Mmer.satellite_hardmasked.fasta.out')):
    lidas = fora = aparadas = deslocadas = 0
    with open(ent) as fh, open(OUT / f'{nome}.out', 'w') as o:
        for i, l in enumerate(fh):
            f = l.split()
            if i < 3 or len(f) < 15:
                o.write(l)
                continue
            lidas += 1
            c = f[4]
            ini, fim = int(f[5]), int(f[6])
            assert 1 <= ini <= fim <= len(a[c]), l
            if c not in corte:
                o.write(l)
                continue
            ini, fim = ini - corte[c], fim - corte[c]
            if fim < 1:
                fora += 1
                continue
            if ini < 1:
                ini = 1
                aparadas += 1
            deslocadas += 1
            f[5], f[6], f[7] = str(ini), str(fim), f'({len(b[c]) - fim})'
            o.write('{:>6} {:>5} {:>4} {:>4}  {:<14} {:>10} {:>10} {:>12} {} {:<22} {:<22} {:>7} {:>7} {:>7} {:>7}{}\n'
                    .format(*f[:15], ' ' + f[15] if len(f) > 15 else ''))
    log.append(f'{nome}: {lidas} anotações; nos 2 contigs cortados: {deslocadas} deslocadas '
               f'({aparadas} aparadas), {fora} removidas')
(OUT / 'conversao_pontas.txt').write_text('\n'.join(log) + '\n')
print('\n'.join(log))
