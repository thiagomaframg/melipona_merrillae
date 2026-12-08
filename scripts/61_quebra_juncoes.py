#!/usr/bin/env python3
"""Cópia do purged.fa de 60_purge com os contigs quebrados nas emendas de 23 N do purge_dups.

Mesma operação de 51_quebra_juncoes.py (os trechos removidos continuam fora), agora antes do Hi-C: não há AGP nem
scaffolds. Pedaços: <contig>_1, _2 ... na ordem do contig. A entrada não é alterada.
Saídas em 61_juncoes_purge: contigs_quebrados.fa e mapa.tsv (coordenadas 1-based no contig do purged.fa).
Uso: python3 -I -B scripts/61_quebra_juncoes.py
"""
import hashlib
import re
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
SRC = P / '60_purge/C_hc62_nhap6_s040/purged.fa'
OUT = P / '61_juncoes_purge'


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


def n50(v):
    s, acc = sum(v), 0
    for x in sorted(v, reverse=True):
        acc += x
        if 2 * acc >= s:
            return x


antes, depois, quebrados, ns = [], [], 0, 0
with open(OUT / 'contigs_quebrados.fa', 'x') as o, open(OUT / 'mapa.tsv', 'x') as m:
    m.write('contig_novo\tcontig_purged\tinicio\tfim\tpb\n')
    for nome, s in fasta(SRC):
        antes.append(len(s))
        b = [(x.start(), x.end()) for x in re.finditer('[Nn]+', s)]
        assert all(e - a == 23 for a, e in b), nome
        quebrados += bool(b)
        ns += sum(e - a for a, e in b)
        ini = [0] + [e for _, e in b]
        fim = [a for a, _ in b] + [len(s)]
        for i, (a, z) in enumerate(zip(ini, fim), 1):
            peca = s[a:z]
            novo = f'{nome}_{i}' if b else nome
            assert len(peca) > 199 and peca[0] not in 'Nn' and peca[-1] not in 'Nn', novo
            o.write(f'>{novo}\n')
            for j in range(0, len(peca), 80):
                o.write(peca[j:j + 80] + '\n')
            depois.append(len(peca))
            if b:
                m.write(f'{novo}\t{nome}\t{a + 1}\t{z}\t{len(peca)}\n')

# verificação a partir do arquivo gravado
lidos = dict(fasta(OUT / 'contigs_quebrados.fa'))
assert len(lidos) == len(depois) and not any(set('Nn') & set(v) for v in lidos.values())
mapa = [l.rstrip('\n').split('\t') for l in open(OUT / 'mapa.tsv')][1:]
pedacos = {}
for novo, orig, a, z, _ in mapa:
    pedacos.setdefault(orig, []).append((int(a), int(z), novo))
for nome, s in fasta(SRC):
    if nome in pedacos:
        assert all(lidos[n] == s[a - 1:z] for a, z, n in pedacos[nome]), nome
    else:
        assert lidos[nome] == s, nome
assert sum(antes) - ns == sum(depois)
rel = ['metrica\tpurged\tquebrado',
       f'contigs\t{len(antes)}\t{len(depois)}', f'pb\t{sum(antes)}\t{sum(depois)}',
       f'N50\t{n50(antes)}\t{n50(depois)}', f'maior\t{max(antes)}\t{max(depois)}', f'menor\t{min(antes)}\t{min(depois)}',
       '', f'contigs quebrados: {quebrados}; N removidos: {ns}; menor pedaço: {min(int(x[4]) for x in mapa)} pb',
       'md5 ' + hashlib.md5(open(OUT / 'contigs_quebrados.fa', 'rb').read()).hexdigest() + '  contigs_quebrados.fa']
(OUT / 'verificacao.txt').write_text('\n'.join(rel) + '\n')
print('\n'.join(rel))
