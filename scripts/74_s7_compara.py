#!/usr/bin/env python3
"""Compara o mapeamento das mesmas leituras contra o scaffold_7 montado e o alternativo (74_s7_teste.sh).

Leitura "inteira" = um único alinhamento com menos de LIMPO pb cortados em cada ponta e sem inserção/deleção >= INDEL.
Uso: python3 -I 74_s7_compara.py
"""
import collections
import os
import re
import statistics
import subprocess

W = os.path.expanduser('~/projetos/asf/seminigra/74_teste_s7')
CIG = re.compile(r'(\d+)([MIDNSHP=X])')
LIM_PONTA = 17_540_000
DESL = 25_071                                   # alternativo = montado - DESL depois do trecho trocado
FIM = {'montado': 17_661_044, 'alternativo': 17_661_044 - DESL, 'alternativo2': 17_661_044 - 16_416}
PONTOS = {'montado': {'a 17.559.912': 17559912, 'b0 17.568.563': 17568563, 'b1 17.577.301': 17577301,
                      'c 17.593.714': 17593714},
          'alternativo': {'J1 17.559.912': 17559912, 'J2 17.568.647': 17559912 + 8735},
          'alternativo2': {'A|Gypsy 17.559.912': 17559912, 'Gypsy|B 17.568.563': 17559912 + 8651,
                           'B|C 17.577.302': 17559912 + 17390}}
# trecho que difere entre as versões, em coordenadas de cada uma
DIF = {'montado': (17559912, 17593719), 'alternativo': (17559912, 17559912 + 8735),
       'alternativo2': (17559912, 17559912 + 17390)}


def le(nome):
    out = subprocess.run(['samtools', 'view', '-F', '0x104', f'{W}/{nome}.bam'], capture_output=True, text=True,
                         check=True).stdout
    r = collections.defaultdict(list)
    for l in out.splitlines():
        f = l.split('\t')
        ops = [(int(n), o) for n, o in CIG.findall(f[5])]
        s = int(f[3])
        ref = sum(n for n, o in ops if o in 'MDN=X')
        cl = ops[0][0] if ops[0][1] in 'SH' else 0
        cr = ops[-1][0] if ops[-1][1] in 'SH' else 0
        tags = dict((x[:2], x[5:]) for x in f[11:])
        # posições de referência das inserções/deleções grandes
        p, grandes = s, []
        for n, o in ops:
            if o in 'ID' and n >= INDEL:
                grandes.append((p, p + (n if o == 'D' else 0), o, n))
            if o in 'MDN=X':
                p += n
        r[f[0]].append(dict(sc=f[2], s=s, e=s + ref - 1, cl=cl, cr=cr, q=int(f[4]), g=grandes,
                            m=sum(n for n, o in ops if o in 'M=X'), de=float(tags.get('de', 0)),
                            qlen=sum(n for n, o in ops if o in 'MIS=XH')))
    return r


def inteira(v):
    return len(v) == 1 and v[0]['cl'] < LIMPO and v[0]['cr'] < LIMPO and not v[0]['g']


def atravessa(x, p, F):
    return x['s'] <= p - F and x['e'] >= p + F and not any(a <= p + F and b >= p - F for a, b, _, _ in x['g'])


def no_trecho(v, nome):
    a, b = DIF[nome]
    return any(x['sc'] == 'scaffold_7' and x['e'] >= a - 1000 and x['s'] <= b + 1000 for x in v)


for LIMPO, INDEL in ((500, 300), (1000, 1000)):
    dados = {n: le(n) for n in FIM}
    todas = set(dados['montado']) | set(dados['alternativo'])
    alvo = [r for r in todas if any(no_trecho(dados[n].get(r, []), n) for n in dados)]
    cat = collections.Counter()
    tam = collections.defaultdict(list)
    for r in alvo:
        v = {n: dados[n].get(r, []) for n in dados}
        nome = 'inteira em: ' + (' + '.join(n for n in v if inteira(v[n])) or 'nenhuma')
        cat[nome] += 1
        tam[nome].append(max(x['qlen'] for x in next(y for y in v.values() if y)))
    print(f'\n######## critério: pontas cortadas < {LIMPO} pb e indel < {INDEL} pb')
    print(f'leituras que tocam o trecho diferente em alguma versão: {len(alvo)}')
    for k, n in cat.most_common():
        print(f'  {k:55s} {n:5d}   comprimento mediano {statistics.median(tam[k]):.0f}')
    for nome, d in dados.items():
        al = [x for v in d.values() for x in v if x['sc'] == 'scaffold_7' and x['e'] >= LIM_PONTA]
        print(f'\n== {nome}')
        for rot, p in PONTOS[nome].items():
            print(f'  atravessam {rot}: ' + ', '.join(
                f"±{F} pb: {sum(atravessa(x, p, F) for x in al)}" for F in (500, 2000, 5000)))
        prof = [(sum(atravessa(x, p, 1000) for x in al), p) for p in range(LIM_PONTA, FIM[nome] - 5000, 250)]
        print(f'  menor número de leituras atravessando (±1000 pb) entre 17,540 Mb e 5 kb do fim: {min(prof)[0]} '
              f'em {min(prof)[1]}; posições com < 5: {sum(n < 5 for n, _ in prof)} de {len(prof)}')
        cortes = sum((x['cl'] >= LIMPO and x['s'] > LIM_PONTA) + (x['cr'] >= LIMPO and x['e'] < FIM[nome] - 2000)
                     for x in al)
        pb_cortado = sum((x['cl'] if x['cl'] >= LIMPO else 0) + (x['cr'] if x['cr'] >= LIMPO else 0) for x in al)
        m = sum(x['m'] for x in al)
        print(f'  alinhamentos na região: {len(al)}; pontas cortadas: {cortes}; pb cortados/alinhados: '
              f'{pb_cortado / 1e6:.2f}/{m / 1e6:.2f} Mb; divergência média: '
              f'{100 * sum(x["de"] * x["m"] for x in al) / m:.2f}%; indels grandes: {sum(len(x["g"]) for x in al)}')
        tot = [x for v in d.values() for x in v]
        print(f'  todas as {len(d)} leituras: {sum(map(inteira, d.values()))} inteiras; '
              f'{len(tot)} alinhamentos; {sum(x["m"] for x in tot) / 1e6:.2f} Mb pareados')
