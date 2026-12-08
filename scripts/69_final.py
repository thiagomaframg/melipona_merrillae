#!/usr/bin/env python3
"""Scaffolds finais (aprovado pelo usuário em 2026-11-30, "cortar e quebrar"), a partir de 67_curadoria/estrita:
  1. quebra as 3 junções do scaffold_29 (bloco de rDNA: ordem e orientação não validáveis);
  2. remove os últimos 127.470 pb de ptg000354l (repetem o começo de ptg000152l) e mantém a junção do scaffold_2.
Nada em 64_/67_ é alterado; saídas em 69_final/ (não sobrescreve). Reordena por tamanho e renumera os scaffolds.
Uso: python3 -I -B scripts/69_final.py
"""
import collections
import hashlib
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
IN = P / '67_curadoria/estrita'
OUT = P / '69_final'
CORTADO, ANTES, REMOVIDO = 'ptg000354l', 15_053_367, 127_470
NOVO = ANTES - REMOVIDO
QUEBRAS = [('ptg000130l', 'ptg001461l'), ('ptg001461l', 'ptg000461l'), ('ptg000461l', 'ptg000106l')]
MOTIVO = 'bloco de rDNA: ordem e orientação não validáveis pelo Hi-C (aprovado em 2026-11-30)'
GAP = 100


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


def grava(o, nome, s, w):
    o.write(f'>{nome}\n')
    for i in range(0, len(s), w):
        o.write(s[i:i + w] + '\n')


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


ctg = dict(fasta(P / '64_pontas_cortadas/contigs.fa'))
assert len(ctg) == 2131 and len(ctg[CORTADO]) == ANTES
total_antes = sum(map(len, ctg.values()))
cauda = ctg[CORTADO][NOVO:]
ctg[CORTADO] = ctg[CORTADO][:NOVO]

# AGP da versão estrita -> blocos [(contig, tamanho, orientação)]
velho = collections.OrderedDict()
for l in open(IN / 'curado.agp'):
    f = l.rstrip('\n').split('\t')
    if f[4] == 'W':
        assert f[6] == '1' and (int(f[7]) == (ANTES if f[5] == CORTADO else len(ctg[f[5]]))), f
        velho.setdefault(f[0], []).append((f[5], len(ctg[f[5]]), f[8]))
    else:
        assert f[4] == 'U' and f[5] == str(GAP), f
junc = {(a[0], b[0]): s for s, v in velho.items() for a, b in zip(v, v[1:])}
assert len(junc) == 4 and all(q in junc for q in QUEBRAS), junc
# o corte tem de ser no fim 3' do componente, junto à junção mantida
v = velho[junc[(CORTADO, 'ptg000152l')]]
assert v[0] == (CORTADO, NOVO, '+') and v[1][0] == 'ptg000152l' and v[1][2] == '+'

blocos = []
for s, parts in velho.items():
    ini = 0
    for j in range(1, len(parts)):
        if (parts[j - 1][0], parts[j][0]) in QUEBRAS:
            blocos.append((s, parts[ini:j]))
            ini = j
    blocos.append((s, parts[ini:]))


def tam(b):
    return sum(n for _, n, _ in b[1]) + GAP * (len(b[1]) - 1)


blocos.sort(key=tam, reverse=True)

OUT.mkdir()  # falha se já existir
with open(OUT / 'contigs.fa', 'w') as o:
    for n, s in ctg.items():
        grava(o, n, s, 80)
with open(OUT / 'trecho_removido.fa', 'w') as o:
    grava(o, f'{CORTADO}:{NOVO + 1}-{ANTES}', cauda, 80)
(OUT / 'mapa_corte.tsv').write_text(
    'contig\tremovido_do_fim\ttamanho_antes\ttamanho_depois\n' f'{CORTADO}\t{REMOVIDO}\t{ANTES}\t{NOVO}\n')
(OUT / 'quebras_manuais.tsv').write_text(
    'versao\tcontig_a\tcontig_b\tmotivo\n' + ''.join(f'estrita\t{a}\t{b}\t{MOTIVO}\n' for a, b in QUEBRAS))
(OUT / 'quebras.tsv').write_text(
    (IN / 'quebras.tsv').read_text()
    + ''.join(f'{junc[(a, b)]} (67_curadoria/estrita)\t{a}\t{b}\tmanual\t0\tnan\tnan\t{MOTIVO}\n' for a, b in QUEBRAS))

nomes = {}
with open(OUT / 'curado.agp', 'w') as agp, open(OUT / 'curado.fa', 'w') as fa, \
        open(OUT / 'origem_scaffolds.tsv', 'w') as org:
    org.write('scaffold_final\tbp\tcontigs\tscaffold_na_estrita_67\n')
    for i, (orig, parts) in enumerate(blocos, 1):
        sid, pos, comp, chunks = f'scaffold_{i}', 0, 0, []
        for k, (c, n, o) in enumerate(parts):
            if k:
                comp += 1
                agp.write(f'{sid}\t{pos + 1}\t{pos + GAP}\t{comp}\tU\t{GAP}\tscaffold\tyes\tproximity_ligation\n')
                pos += GAP
                chunks.append('N' * GAP)
            comp += 1
            agp.write(f'{sid}\t{pos + 1}\t{pos + n}\t{comp}\tW\t{c}\t1\t{n}\t{o}\n')
            pos += n
            chunks.append(ctg[c] if o == '+' else rc(ctg[c]))
        s = ''.join(chunks)
        assert len(s) == pos == tam((orig, parts))
        grava(fa, sid, s, 80)
        org.write(f'{sid}\t{pos}\t{len(parts)}\t{orig}\n')
        nomes[sid] = (orig, md5(s))
# AGP só para o 'juicer pre': o trecho removido entra como última sequência (as coordenadas do .bin são do contig inteiro)
(OUT / 'juicer.agp').write_text(
    (OUT / 'curado.agp').read_text()
    + f'trecho_removido\t1\t{REMOVIDO}\t1\tW\t{CORTADO}\t{NOVO + 1}\t{ANTES}\t+\n')

# conferências, relendo o que foi gravado
usados = collections.Counter(c for _, p in blocos for c, _, _ in p)
assert set(usados) == set(ctg) and max(usados.values()) == 1
novo_fa = dict(fasta(OUT / 'curado.fa'))
antigo_fa = dict(fasta(IN / 'curado.fa'))
mudados = {junc[q] for q in QUEBRAS} | {junc[(CORTADO, 'ptg000152l')]}
assert {md5(s) for n, s in antigo_fa.items() if n not in mudados} == {
    h for orig, h in nomes.values() if orig not in mudados}
s2 = junc[(CORTADO, 'ptg000152l')]
sid2 = next(s for s, (orig, _) in nomes.items() if orig == s2)
assert novo_fa[sid2] == antigo_fa[s2][:NOVO] + antigo_fa[s2][ANTES:]
assert dict(fasta(OUT / 'contigs.fa')) == ctg
total = sum(map(len, novo_fa.values()))
ngap = sum(len(p) - 1 for _, p in blocos)
assert total == total_antes - REMOVIDO + GAP * ngap


def nx(v, x):
    v, ac = sorted(v, reverse=True), 0
    for n in v:
        ac += n
        if ac >= sum(v) * x:
            return n


L = [len(s) for s in novo_fa.values()]
C = [len(s) for s in ctg.values()]
res = [f'scaffolds: {len(L)}; {total} pb; N50 {nx(L, .5)}; N90 {nx(L, .9)}; maior {max(L)}; junções: {ngap}',
       f'contigs: {len(C)}; {sum(C)} pb; N50 {nx(C, .5)}; N90 {nx(C, .9)}; maior {max(C)}',
       'scaffolds alterados (novo <- estrita 67): ' + ', '.join(
           f'{s} ({len(novo_fa[s])} pb) <- {o}' for s, (o, _) in nomes.items() if o in mudados)]
for f in ('contigs.fa', 'curado.fa', 'curado.agp'):
    res.append(f'md5 {f}: {hashlib.md5((OUT / f).read_bytes()).hexdigest()}')
(OUT / 'resumo.txt').write_text('\n'.join(res) + '\n')
print('\n'.join(res))
