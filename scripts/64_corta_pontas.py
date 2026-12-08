#!/usr/bin/env python3
"""Cópia de 62_sem_organela/contigs.fa sem as duas pontas com resto de adaptador ONT.

Pontos definidos pelas leituras (61_juncoes_purge/pontas/apoio.txt); corte aprovado pelo usuário em 2026-11-29.
Os nomes dos contigs são mantidos; mapa.tsv registra o deslocamento (posição nova = posição antiga - removido).
A entrada não é alterada. Uso: python3 -I -B scripts/64_corta_pontas.py
"""
import hashlib
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
SRC = P / '62_sem_organela/contigs.fa'
OUT = P / '64_pontas_cortadas'
# contig: (pb removidos do começo, tamanho esperado antes do corte, sítio do adaptador 1-based)
CORTE = {'ptg000397l_1': (1613, 1182156, (1569, 1589)), 'ptg001512l': (1029, 35809, (1002, 1029))}
MOTIVO = 'GTTCAGTTACGTATTGC'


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


def rc(x):
    return x[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def n50(v):
    s, acc = sum(v), 0
    for x in sorted(v, reverse=True):
        acc += x
        if 2 * acc >= s:
            return x


OUT.mkdir(exist_ok=True)
antes, depois, feitos = [], [], []
with open(OUT / 'contigs.fa', 'x') as o:
    for nome, s in fasta(SRC):
        antes.append(len(s))
        if nome in CORTE:
            k, tam, (a, b) = CORTE[nome]
            assert len(s) == tam and k >= b, nome
            sitio = s[a - 1:b]
            s = s[k:]
            assert sitio not in s and rc(sitio) not in s, f'trecho do adaptador ainda presente em {nome}'
            assert MOTIVO not in s[:5000] and rc(MOTIVO) not in s[:5000], nome
            feitos.append((nome, k, tam, len(s), sitio))
        o.write(f'>{nome}\n')
        for i in range(0, len(s), 80):
            o.write(s[i:i + 80] + '\n')
        depois.append(len(s))
assert {x[0] for x in feitos} == set(CORTE)

orig, novo = dict(fasta(SRC)), dict(fasta(OUT / 'contigs.fa'))
assert list(orig) == list(novo)
assert all(novo[c] == orig[c][CORTE.get(c, (0,))[0]:] for c in orig)
with open(OUT / 'mapa.tsv', 'x') as m:
    m.write('contig\tremovido_do_comeco\ttamanho_antes\ttamanho_depois\ttrecho_do_sitio\n')
    for x in feitos:
        m.write('\t'.join(map(str, x)) + '\n')
rel = ['metrica\tantes\tdepois', f'contigs\t{len(antes)}\t{len(depois)}', f'pb\t{sum(antes)}\t{sum(depois)}',
       f'N50\t{n50(antes)}\t{n50(depois)}', f'maior\t{max(antes)}\t{max(depois)}', f'menor\t{min(antes)}\t{min(depois)}', '',
       'md5 ' + hashlib.md5((OUT / 'contigs.fa').read_bytes()).hexdigest() + '  contigs.fa',
       'md5 ' + hashlib.md5(SRC.read_bytes()).hexdigest() + '  ../62_sem_organela/contigs.fa (entrada)']
(OUT / 'verificacao.txt').write_text('\n'.join(rel) + '\n')
print((OUT / 'mapa.tsv').read_text())
print('\n'.join(rel))
