#!/usr/bin/env python3
"""Cópia da montagem (sem organela) com os contigs quebrados nas emendas de 23 N do purge_dups.

Equivale a ter rodado get_seqs com -s nesses pontos (os trechos removidos continuam fora).
Aprovado pelo usuário em 2026-11-28; ver 50_juncoes_purge/RESUMO.md. As entradas não são alteradas.
Pedaços: <contig>_1, _2 ... na ordem do contig; o scaffold correspondente recebe o mesmo sufixo.
Saídas em 51_montagem_quebrada: scaffolds.fa, scaffolds.agp, contigs.fa, mapa.tsv (pedaços quebrados) e
conversao.agp (componentes = contigs originais com coordenadas parciais, usado para converter anotações).
"""
import os
import re

P = '/home/thiagomafra/projetos/asf/seminigra'
SRC = P + '/49_mitocondria/07_montagem_sem_organela'
OUT = P + '/51_montagem_quebrada'
os.makedirs(OUT, exist_ok=True)
T = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def rc(s):
    return s.translate(T)[::-1]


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


def grava(o, nome, seq):
    o.write(f'>{nome}\n')
    for i in range(0, len(seq), 80):
        o.write(seq[i:i + 80] + '\n')


cab, linhas = [], {}
for l in open(SRC + '/curado_sem_organela.agp'):
    if l[0] == '#':
        cab.append(l)
    elif l.strip():
        f = l.rstrip('\n').split('\t')
        linhas.setdefault(f[0], []).append(f)

sf = open(OUT + '/scaffolds.fa', 'w')
cf = open(OUT + '/contigs.fa', 'w')
agp = open(OUT + '/scaffolds.agp', 'w')
conv = open(OUT + '/conversao.agp', 'w')
mapa = open(OUT + '/mapa.tsv', 'w')
agp.writelines(cab)
agp.write('# 2026-11-28: contigs quebrados nas emendas de 23 N do purge_dups (scripts/51_quebra_juncoes.py)\n')
mapa.write('contig_novo\tcontig_original\tini_original\tfim_original\tpb\tscaffold_novo\tscaffold_original\torientacao\n')

nsc = nct = quebrados = ns = 0
vistos = []
for scaf, seq in fasta(SRC + '/curado_sem_organela.fa'):
    comps = linhas[scaf]
    ws = [f for f in comps if f[4] == 'W']
    blocos = {}
    for f in ws:
        x = seq[int(f[1]) - 1:int(f[2])]
        if f[8] == '-':
            x = rc(x)
        assert f[6] == '1' and len(x) == int(f[7])
        blocos[f[5]] = (x, [(m.start(), m.end()) for m in re.finditer('[Nn]+', x)])
    if not any(b for _, b in blocos.values()):
        grava(sf, scaf, seq)
        nsc += 1
        for f in comps:
            agp.write('\t'.join(f) + '\n')
            conv.write('\t'.join(f) + '\n')
        for f in ws:
            grava(cf, f[5], blocos[f[5]][0])
            nct += 1
            vistos.append(f[5])
        continue
    assert len(comps) == 1, f'scaffold com emenda e mais de um componente: {scaf}'
    f = comps[0]
    ctg, fita = f[5], f[8]
    x, b = blocos[ctg]
    assert all(e - s == 23 for s, e in b)
    quebrados += 1
    ns += sum(e - s for s, e in b)
    vistos.append(ctg)
    ini = [0] + [e for _, e in b]
    fim = [s for s, _ in b] + [len(x)]
    for i, (a, z) in enumerate(zip(ini, fim), 1):
        peca = x[a:z]
        assert len(peca) > 199 and peca[0] not in 'Nn' and peca[-1] not in 'Nn'
        nc, nsn = f'{ctg}_{i}', f'{scaf}_{i}'
        grava(cf, nc, peca)
        grava(sf, nsn, rc(peca) if fita == '-' else peca)
        agp.write(f'{nsn}\t1\t{len(peca)}\t1\tW\t{nc}\t1\t{len(peca)}\t{fita}\n')
        conv.write(f'{nsn}\t1\t{len(peca)}\t1\tW\t{ctg}\t{a + 1}\t{z}\t{fita}\n')
        mapa.write(f'{nc}\t{ctg}\t{a + 1}\t{z}\t{len(peca)}\t{nsn}\t{scaf}\t{fita}\n')
        nsc += 1
        nct += 1
for o in (sf, cf, agp, conv, mapa):
    o.close()
print(f'{quebrados} contigs quebrados; {ns} N removidos; {nsc} scaffolds, {nct} contigs')
