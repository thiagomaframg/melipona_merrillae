#!/usr/bin/env python3
"""Segunda passada depois do porechop (lê FASTQ da entrada padrão e escreve na saída padrão).

Corta o começo das leituras que ainda têm o motivo do adaptador nos primeiros 100 pb (até 1 pb depois do motivo)
e descarta as que ficarem com menos de 1.000 pb. Grava contagens no JSON dado como argumento.
Uso: ... | python3 -I 56_corta_restos.py contagens.json
"""
import collections
import json
import sys

MOTIVO = 'GTTCAGTTACGTATTGC'
SEGUNDO = 'TACTTCGTTCAGTT'          # trecho anterior do adaptador, só para medir o que sobra
JANELA, MINIMO = 100, 1000
c = collections.Counter()
e, s = sys.stdin, sys.stdout
while True:
    nome = e.readline()
    if not nome:
        break
    seq, mais, qual = e.readline().rstrip('\n'), e.readline(), e.readline().rstrip('\n')
    assert nome[0] == '@' and mais[0] == '+' and len(seq) == len(qual), f'FASTQ inválido em {nome!r}'
    c['entrada'] += 1
    c['pb_entrada'] += len(seq)
    cortes = 0
    p = seq.find(MOTIVO, 0, JANELA)
    while p >= 0:
        n = p + len(MOTIVO) + 1
        seq, qual = seq[n:], qual[n:]
        cortes += 1
        p = seq.find(MOTIVO, 0, JANELA)
    c['cortadas'] += bool(cortes)
    if len(seq) < MINIMO:
        c['descartadas_curtas'] += 1
        continue
    c['saida'] += 1
    c['pb_saida'] += len(seq)
    c['resto_segundo_motivo'] += seq.find(SEGUNDO, 0, JANELA) >= 0
    s.write(f'{nome}{seq}\n+\n{qual}\n')
json.dump(c, open(sys.argv[1], 'w'))
