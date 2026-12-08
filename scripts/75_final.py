#!/usr/bin/env python3
"""Nova versão da montagem (aprovado pelo usuário em 2026-12-01, "Aplicar versão 1"), a partir de 69_final.

Única mudança, no contig ptg000034l (= scaffold_7), em coordenadas da 69_final:
    novo = [1..17.559.912] + inverso_complementar([17.568.563..17.577.297]) + [17.593.719..17.661.044]
Saem [17.559.913..17.568.562] e [17.577.298..17.593.718] (cópias de LTR/Gypsy). Evidência: 74_teste_s7/RESUMO.md.
Nada em 69_final é alterado; a pasta 75_final não pode existir.
Uso: python3 -I scripts/75_final.py
"""
import hashlib
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
IN, OUT = P / '69_final', P / '75_final'
CTG, SCF = 'ptg000034l', 'scaffold_7'
ANTES = 17_661_044
A = (1, 17_559_912)
B = (17_568_563, 17_577_297)
C = (17_593_719, ANTES)
FORA = [(A[1] + 1, B[0] - 1), (B[1] + 1, C[0] - 1)]
NOVO = (A[1] - A[0] + 1) + (B[1] - B[0] + 1) + (C[1] - C[0] + 1)
MD5 = {'curado.fa': 'e0d116d31c74528753d0484c94823035', 'contigs.fa': 'c35eb7de388e418200bdf93147eb966f'}


def md5_arq(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for bloco in iter(lambda: f.read(1 << 24), b''):
            h.update(bloco)
    return h.hexdigest()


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


def grava(o, nome, s):
    o.write(f'>{nome}\n')
    for i in range(0, len(s), 80):
        o.write(s[i:i + 80] + '\n')


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))


def corta(s, faixa):
    return s[faixa[0] - 1:faixa[1]]


def edita(s):
    assert len(s) == ANTES
    n = corta(s, A) + rc(corta(s, B)) + corta(s, C)
    assert len(n) == NOVO
    return n


for f, h in MD5.items():
    assert md5_arq(IN / f) == h, f
ctg = dict(fasta(IN / 'contigs.fa'))
scf = dict(fasta(IN / 'curado.fa'))
assert scf[SCF] == ctg[CTG], 'scaffold_7 deveria ser o contig inteiro na orientação +'
removidos = [(f'{CTG}:{a}-{b}', corta(ctg[CTG], (a, b))) for a, b in FORA]
antigos = {n: len(s) for n, s in scf.items()}
ctg[CTG] = edita(ctg[CTG])
scf[SCF] = edita(scf[SCF])
L = [len(s) for s in scf.values()]
assert L == sorted(L, reverse=True), 'a ordem por tamanho mudaria: renumerar'

OUT.mkdir()
for nome, d in (('contigs.fa', ctg), ('curado.fa', scf)):
    with open(OUT / nome, 'w') as o:
        for n, s in d.items():
            grava(o, n, s)
with open(OUT / 'trecho_removido.fa', 'w') as o:
    o.write((IN / 'trecho_removido.fa').read_text())
    for n, s in removidos:
        grava(o, n, s)
for f in ('mapa_corte.tsv', 'quebras.tsv', 'quebras_manuais.tsv'):
    (OUT / f).write_text((IN / f).read_text())
(OUT / 'edicao_s7.tsv').write_text(
    'contig\tparte\tini_69\tfim_69\torientacao\tini_novo\tfim_novo\n'
    f'{CTG}\tA\t{A[0]}\t{A[1]}\t+\t1\t{A[1]}\n'
    f'{CTG}\tB\t{B[0]}\t{B[1]}\t-\t{A[1] + 1}\t{A[1] + B[1] - B[0] + 1}\n'
    f'{CTG}\tC\t{C[0]}\t{C[1]}\t+\t{A[1] + B[1] - B[0] + 2}\t{NOVO}\n')


def troca(texto, velho, novo):
    assert texto.count(velho) == 1, velho
    return texto.replace(velho, novo)


linha = f'{SCF}\t1\t{ANTES}\t1\tW\t{CTG}\t1\t{ANTES}\t+\n'
agp = (IN / 'curado.agp').read_text()
(OUT / 'curado.agp').write_text(troca(agp, linha, f'{SCF}\t1\t{NOVO}\t1\tW\t{CTG}\t1\t{NOVO}\t+\n'))
# AGP só para o 'juicer pre' (yahs.bin está nas coordenadas dos contigs originais): o contig entra em três partes e os
# trechos retirados como sequências à parte, descartadas depois
partes, pos = [], 0
for k, (faixa, o_) in enumerate(((A, '+'), (B, '-'), (C, '+')), 1):
    n = faixa[1] - faixa[0] + 1
    partes.append(f'{SCF}\t{pos + 1}\t{pos + n}\t{k}\tW\t{CTG}\t{faixa[0]}\t{faixa[1]}\t{o_}\n')
    pos += n
juicer = troca((IN / 'juicer.agp').read_text(), linha, ''.join(partes))
for k, (a, b) in enumerate(FORA, 2):
    juicer += f'trecho_removido_{k}\t1\t{b - a + 1}\t1\tW\t{CTG}\t{a}\t{b}\t+\n'
(OUT / 'juicer.agp').write_text(juicer)
org = (IN / 'origem_scaffolds.tsv').read_text()
(OUT / 'origem_scaffolds.tsv').write_text(troca(org, f'{SCF}\t{ANTES}\t1\t', f'{SCF}\t{NOVO}\t1\t'))

# conferências, relendo o que foi gravado
novo_scf, velho_scf = dict(fasta(OUT / 'curado.fa')), dict(fasta(IN / 'curado.fa'))
assert list(novo_scf) == list(velho_scf)
assert [n for n in novo_scf if novo_scf[n] != velho_scf[n]] == [SCF]
novo_ctg, velho_ctg = dict(fasta(OUT / 'contigs.fa')), dict(fasta(IN / 'contigs.fa'))
assert [n for n in novo_ctg if novo_ctg[n] != velho_ctg[n]] == [CTG] and novo_ctg[CTG] == novo_scf[SCF]
assert sum(map(len, novo_scf.values())) == sum(antigos.values()) - (ANTES - NOVO)


def nx(v, x):
    v, ac = sorted(v, reverse=True), 0
    for n in v:
        ac += n
        if ac >= sum(v) * x:
            return n


L = [len(s) for s in novo_scf.values()]
K = [len(s) for s in novo_ctg.values()]
res = [f'scaffolds: {len(L)}; {sum(L)} pb; N50 {nx(L, .5)}; N90 {nx(L, .9)}; maior {max(L)}; junções: '
       f'{(OUT / "curado.agp").read_text().count("proximity_ligation")}',
       f'contigs: {len(K)}; {sum(K)} pb; N50 {nx(K, .5)}; N90 {nx(K, .9)}; maior {max(K)}',
       f'única sequência alterada em relação a 69_final: {SCF} / {CTG}, {ANTES} -> {NOVO} pb ({NOVO - ANTES})']
for f in ('contigs.fa', 'curado.fa', 'curado.agp'):
    res.append(f'md5 {f}: {md5_arq(OUT / f)}')
(OUT / 'resumo.txt').write_text('\n'.join(res) + '\n')
print('\n'.join(res))
