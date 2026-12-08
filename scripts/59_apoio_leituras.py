#!/usr/bin/env python3
"""Conta as leituras (sem adaptador) com sequência idêntica à da montagem nova em cada sítio interno restante.

Por sítio: trecho que cobre o achado com 20 pb de cada lado ("atravessa") e dois trechos vizinhos de 40 pb
(esquerda e direita), nas duas fitas. Sítio genuíno: "atravessa" parecido com os vizinhos.

Uso (na raiz do projeto, depois do 58):  python3 -I scripts/59_apoio_leituras.py
"""
import os
import subprocess

P = os.getcwd()
D = P + '/57_hifiasm_porechop/restos'
ASM = P + '/57_hifiasm_porechop/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.fa'
READS = P + '/02_trim/ont/ONT_porechop.q25.l1000.fq.gz'


def rc(x):
    return x[::-1].translate(str.maketrans('ACGT', 'TGCA'))


sitios = [l.rstrip('\n').split('\t') for l in open(D + '/nova.sitios.tsv')][1:]
sitios = [(c, int(a) - 1, int(b), int(t)) for q, c, a, b, t, loc in sitios if q == 'adaptador' and loc == 'interno']
quer = {s[0] for s in sitios}
seqs, n = {}, None
for l in open(ASM):
    if l[0] == '>':
        n = l[1:].split()[0]
    elif n in quer:
        seqs[n] = seqs.get(n, '') + l.strip().upper()
pad = []
for c, a, b, t in sitios:
    s = seqs[c]
    pad.append({'atravessa': s[a - 20:b + 20], 'esquerda': s[a - 60:a - 20], 'direita': s[b + 20:b + 60]})
open(D + '/padroes.txt', 'w').write(''.join(f'{x}\n{rc(x)}\n' for p in pad for x in p.values()))
hits = D + '/leituras_com_trechos.txt'
subprocess.run(['bash', '-o', 'pipefail', '-c',
                f"pigz -dc '{READS}' | {{ LC_ALL=C grep -F -f '{D}/padroes.txt' || [ $? = 1 ]; }} > '{hits}.tmp'"],
               check=True)
os.rename(hits + '.tmp', hits)
leituras = open(hits).read().split()
with open(D + '/apoio_leituras.tsv', 'w') as o:
    o.write('contig\tinicio\tfim\tdist_ponta\tatravessa\tesquerda\tdireita\n')
    for (c, a, b, t), p in zip(sitios, pad):
        v = [sum(x in r or rc(x) in r for r in leituras) for x in p.values()]
        o.write('\t'.join(map(str, [c, a + 1, b, min(a, t - b)] + v)) + '\n')
print(open(D + '/apoio_leituras.tsv').read())
