#!/usr/bin/env python3
"""Leva as regiões de satélite do primário (60_purge) para as coordenadas dos contigs finais (64_pontas_cortadas).

Cada contig final é um trecho exato de um contig do primário (purge_dups, quebra das emendas e corte das pontas só
retiram sequência): o deslocamento é achado por busca exata, exigindo ocorrência única.
Saídas em 67_curadoria: origem_contigs.tsv, satellite_regions.bed, sat196_only.bed. As entradas não são alteradas.
Uso: python3 -I -B scripts/67_prepara_curadoria.py
"""
import collections
import re
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
PRIM = P / '57_hifiasm_porechop/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.fa'
CTG = P / '64_pontas_cortadas/contigs.fa'
BEDS = P / '60_purge/C_hc62_nhap6_s040'
OUT = P / '67_curadoria'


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


OUT.mkdir(exist_ok=True)
prim = dict(fasta(PRIM))
origem = {}
for nome, s in fasta(CTG):
    o = re.sub(r'_\d+$', '', nome)
    i = prim[o].find(s)
    assert i >= 0 and prim[o].find(s, i + 1) < 0, nome
    origem[nome] = (o, i, len(s))
with open(OUT / 'origem_contigs.tsv', 'w') as f:
    f.write('contig\tcontig_primario\tdeslocamento\tpb\n')
    for n, v in origem.items():
        f.write('\t'.join(map(str, (n, *v))) + '\n')
por_prim = collections.defaultdict(list)
for n, (o, i, L) in origem.items():
    por_prim[o].append((i, i + L, n))
total = sum(v[2] for v in origem.values())
for arq in ('satellite_regions.bed', 'sat196_only.bed'):
    out = collections.defaultdict(list)
    for l in open(BEDS / arq):
        c, a, b = l.split()[:3]
        a, b = int(a), int(b)
        for ini, fim, n in por_prim.get(c, ()):
            x, y = max(a, ini), min(b, fim)
            if x < y:
                out[n].append((x - ini, y - ini))
    pb = 0
    with open(OUT / arq, 'w') as f:
        for n in origem:
            for a, b in sorted(out.get(n, ())):
                f.write(f'{n}\t{a}\t{b}\n')
                pb += b - a
    print(f'{arq}: {pb / 1e6:.1f} Mb ({100 * pb / total:.1f}% dos {total} pb)')
print(f'{len(origem)} contigs localizados no primário')
