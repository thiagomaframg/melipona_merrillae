#!/usr/bin/env python3
"""Leva a anotação de repetições da 69_final para as coordenadas da 75_final (só muda ptg000034l; ver
75_final/edicao_s7.tsv).

.out: anotações nos trechos retirados saem; as que atravessam uma borda são aparadas (sobras < 10 pb saem); no trecho B
as posições são espelhadas e a fita invertida; "(left)" é recalculado. As posições no consenso não são recalculadas.
arrays_contigs.tsv (TRF): mesmas regras, para as entradas além do trecho A.
.align: saem os blocos que começam num trecho retirado (usados só na divergência).
Uso: 75_converte_s7.py <align passo 1> <align passo 2> <pasta temporária dos .align>
"""
import csv
import re
import sys
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
IN, OUT = P / '69_final/repeats', P / '75_final/repeats'
al1, al2, tmp = map(Path, sys.argv[1:4])
CTG = 'ptg000034l'
partes = [(int(r['ini_69']), int(r['fim_69']), r['orientacao'], int(r['ini_novo']), int(r['fim_novo']))
          for r in csv.DictReader(open(P / '75_final/edicao_s7.tsv'), delimiter='\t')]
NOVO = partes[-1][4]
MIN = 10


def converte(ini, fim):
    """[(ini_novo, fim_novo, invertida, aparada)] para cada parte mantida que o intervalo toca."""
    saida = []
    for a, b, o, na, nb in partes:
        x, y = max(ini, a), min(fim, b)
        if y < x:
            continue
        aparada = (x, y) != (ini, fim)
        if aparada and y - x + 1 < MIN:
            continue
        if o == '+':
            saida.append((na + x - a, na + y - a, False, aparada))
        else:
            saida.append((na + b - y, na + b - x, True, aparada))
    return saida


log = [f'novo tamanho de {CTG}: {NOVO}']
for nome in ('passo1', 'passo2'):
    cab, outras, deste = [], [], []
    lidas = mantidas = fora = aparadas = invertidas = 0
    with open(IN / f'{nome}.out') as fh, open(OUT / f'{nome}.out', 'w') as o:
        bloco = []

        def descarrega():
            for _, f in sorted(bloco, key=lambda r: r[0]):
                o.write('{:>6} {:>5} {:>4} {:>4}  {:<14} {:>10} {:>10} {:>12} {} {:<22} {:<22} {:>7} {:>7} {:>7} '
                        '{:>7}{}\n'.format(*f[:15], ' ' + f[15] if len(f) > 15 else ''))
            bloco.clear()

        for i, l in enumerate(fh):
            f = l.split()
            if i < 3 or len(f) < 15 or f[4] != CTG:
                descarrega()
                o.write(l)
                continue
            lidas += 1
            pedacos = converte(int(f[5]), int(f[6]))
            fora += not pedacos
            for x, y, inv, aparada in pedacos:
                g = list(f)
                if inv:
                    g[8] = 'C' if g[8] == '+' else '+'
                    g[11], g[13] = g[13], g[11]
                    invertidas += 1
                g[5], g[6], g[7] = str(x), str(y), f'({NOVO - y})'
                bloco.append((x, g))
                mantidas += 1
                aparadas += aparada
        descarrega()
    log.append(f'{nome}.out: {lidas} anotações no contig; {mantidas} mantidas ({aparadas} aparadas, {invertidas} '
               f'espelhadas), {fora} retiradas')

mudadas = retiradas = 0
with open(IN / 'arrays_contigs.tsv') as fh, open(OUT / 'arrays_contigs.tsv', 'w') as o:
    o.write(next(fh))
    for l in fh:
        f = l.split('\t')
        c, _, janela = f[0].partition('_sliding:')
        desl = int(janela.split('-')[0]) - 1 if janela else 0
        ini, fim = desl + int(f[1]), desl + int(f[2])
        if c != CTG or fim <= partes[0][1]:
            o.write(l)
            continue
        pedacos = converte(ini, fim)
        retiradas += not pedacos
        for x, y, *_ in pedacos:
            g = list(f)
            g[0], g[1], g[2] = CTG, str(x), str(y)
            o.write('\t'.join(g))
            mudadas += 1
log.append(f'arrays_contigs.tsv: {mudadas} entradas convertidas e {retiradas} retiradas além do trecho A')

cab_al = re.compile(r'^\d+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+(\S+)\s+(\d+)\s+(\d+)\s+\(')
fora_faixas = [(partes[0][1] + 1, partes[1][0] - 1), (partes[1][1] + 1, partes[2][0] - 1)]
# o corte da 69_final (fim de ptg000354l) também se aplica, porque os .align são os originais
corte = {r['contig']: int(r['tamanho_depois'])
         for r in csv.DictReader(open(P / '75_final/mapa_corte.tsv'), delimiter='\t')}
for nome, path in (('passo1', al1), ('passo2', al2)):
    blocos = fora = 0
    manter = True
    with open(path) as fh, open(tmp / f'{nome}.align', 'w') as o:
        for l in fh:
            if l[:1].isdigit():
                m = cab_al.match(l)
                assert m, l
                blocos += 1
                c, ini = m.group(1), int(m.group(2))
                manter = not (c in corte and ini > corte[c]) and not (
                    c == CTG and any(a <= ini <= b for a, b in fora_faixas))
                fora += not manter
            if manter:
                o.write(l)
    log.append(f'{nome}.align: {blocos} blocos; {fora} retirados (inclui o corte da 69_final)')

(OUT / 'conversao_s7.txt').write_text('\n'.join(log) + '\n')
print('\n'.join(log))
