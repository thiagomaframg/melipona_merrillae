#!/usr/bin/env python3
"""Leituras ONT ao redor de pontos suspeitos (CSE do CRAQ). Só leitura do BAM.
Uso: python3 -I 73_cse_leituras.py <bam> <scaffold:pos> [...]
Atravessa = um mesmo alinhamento cobre de pos-F a pos+F. Cortada = alinhamento que começa/termina a <= 200 pb do ponto
com >= 500 pb cortados desse lado; o destino do trecho cortado vem da marca SA."""
import collections
import re
import subprocess
import sys

CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def alinhamento(cigar, pos):
    ops = [(int(n), o) for n, o in CIG.findall(cigar)]
    ref = sum(n for n, o in ops if o in 'MDN=X')
    cl = ops[0][0] if ops[0][1] in 'SH' else 0
    cr = ops[-1][0] if ops[-1][1] in 'SH' else 0
    qal = sum(n for n, o in ops if o in 'MI=X')
    return pos, pos + ref - 1, cl, cr, qal


def faixa_na_leitura(cl, cr, qal, fita):
    return (cl, cl + qal) if fita == '+' else (cr, cr + qal)


bam = sys.argv[1]
for alvo in sys.argv[2:]:
    sc, p = alvo.split(':')
    p = int(p)
    reads = []
    out = subprocess.run(['samtools', 'view', '-F', '0x704', bam, f'{sc}:{max(1, p - 20000)}-{p + 20000}'],
                         capture_output=True, text=True, check=True).stdout
    for l in out.splitlines():
        f = l.split('\t')
        s, e, cl, cr, qal = alinhamento(f[5], int(f[3]))
        sa = next((x[5:] for x in f[11:] if x.startswith('SA:Z:')), '')
        de = next((float(x[5:]) for x in f[11:] if x.startswith('de:f:')), None)
        reads.append(dict(n=f[0], flag=int(f[1]), q=int(f[4]), s=s, e=e, cl=cl, cr=cr, qal=qal, sa=sa, de=de))
    print(f'\n######## {sc}:{p}')
    for mq in (0, 20):
        r = [x for x in reads if x['q'] >= mq]
        prof = []
        for off in (-20000, -10000, -5000, -2000, -500, 0, 500, 2000, 5000, 10000, 20000):
            prof.append(f"{off // 1 if off else 0}:{sum(x['s'] <= p + off <= x['e'] for x in r)}")
        span = {F: sum(x['s'] <= p - F and x['e'] >= p + F for x in r) for F in (100, 500, 2000, 5000, 10000)}
        esq = [x for x in r if abs(x['e'] - p) <= 200 and x['cr'] >= 500]
        dire = [x for x in r if abs(x['s'] - p) <= 200 and x['cl'] >= 500]
        print(f'MAPQ>={mq}: profundidade por deslocamento {" ".join(prof)}')
        print(f'  atravessam ±F pb: {span}')
        print(f'  cortadas no ponto: terminam aqui (vindo da esquerda) {len(esq)}; começam aqui (indo à direita) {len(dire)}')
    print('  detalhes das cortadas e das que atravessam ±500 pb (MAPQ>=0):')
    for x in sorted(reads, key=lambda x: x['s']):
        e_ = abs(x['e'] - p) <= 200 and x['cr'] >= 500
        d_ = abs(x['s'] - p) <= 200 and x['cl'] >= 500
        sp = x['s'] <= p - 500 and x['e'] >= p + 500
        if not (e_ or d_ or sp):
            continue
        tipo = 'FIM' if e_ else 'INI' if d_ else 'ATR'
        dest = []
        for a in x['sa'].split(';'):
            if not a:
                continue
            c, pos, fita, cig, q, nm = a.split(',')
            s, e, cl, cr, qal = alinhamento(cig, int(pos))
            dest.append(f'{c}:{s}-{e}({fita},q{q})')
        L = x['cl'] + x['cr'] + x['qal']
        print(f"   {tipo} {x['n'][:12]} q{x['q']:<2} ref {x['s']}-{x['e']} fita {'-' if x['flag'] & 16 else '+'} "
              f"corte {x['cl']}/{x['cr']} de {L} de={x['de']} | SA: {' ; '.join(dest[:4]) or '-'}")
