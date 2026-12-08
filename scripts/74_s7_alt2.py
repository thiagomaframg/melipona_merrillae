#!/usr/bin/env python3
"""Cópia da montagem com o scaffold_7 na versão alternativa 2 (ver 74_s7_teste.sh). Não altera a entrada.
Uso: python3 -I 74_s7_alt2.py <curado.fa> <saida.fa>"""
import sys

TAB = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def registros(caminho):
    nome, buf = None, []
    for linha in open(caminho):
        if linha[0] == '>':
            if nome:
                yield nome, ''.join(buf)
            nome, buf = linha[1:].split()[0], []
        else:
            buf.append(linha.strip())
    yield nome, ''.join(buf)


with open(sys.argv[2], 'w') as saida:
    for nome, s in registros(sys.argv[1]):
        if nome == 'scaffold_7':
            assert len(s) == 17661044
            s = s[:17559912] + s[17568562:17585952].translate(TAB)[::-1] + s[17593718:]
            assert len(s) == 17559912 + 17390 + 67326
            print('scaffold_7 alternativo 2:', len(s), 'pb')
        saida.write(f'>{nome}\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n')
