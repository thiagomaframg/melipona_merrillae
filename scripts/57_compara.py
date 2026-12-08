#!/usr/bin/env python3
"""Compara dois primários brutos do hifiasm (antigo x leituras sem adaptador): tamanho, contiguidade, BUSCO e
restos de adaptador. Uso: 57_compara.py <pasta antiga> <pasta nova> <pasta de saída com fcs/antiga e fcs/nova>"""
import re
import sys

MOTIVO = 'GTTCAGTTACGTATTGC'
INV = MOTIVO[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def contigs(path):
    s = []
    for l in open(path):
        if l[0] == '>':
            if s:
                yield ''.join(s).upper()
            s = []
        else:
            s.append(l.strip())
    yield ''.join(s).upper()


def mede(pasta, fcs):
    tam, pontas, interno, cg = [], 0, 0, 0
    for q in contigs(pasta + '/ont_q25.bp.p_ctg.fa'):
        tam.append(len(q))
        cg += q.count('G') + q.count('C')
        pontas += (MOTIVO in q[:100] or INV in q[:100]) + (MOTIVO in q[-100:] or INV in q[-100:])
        interno += MOTIVO in q[100:-100] or INV in q[100:-100]
    tam.sort(reverse=True)
    total = sum(tam)

    def nx(f):
        soma = 0
        for i, t in enumerate(tam):
            soma += t
            if soma >= f * total:
                return t, i + 1

    r = {'contigs': len(tam), 'total_pb': total, 'N50_pb': nx(.5)[0], 'L50': nx(.5)[1], 'N90_pb': nx(.9)[0],
         'maior_pb': tam[0], 'contigs_>=1Mb': sum(t >= 1e6 for t in tam), 'pb_em_>=1Mb': sum(t for t in tam if t >= 1e6),
         'contigs_>=10Mb': sum(t >= 1e7 for t in tam), 'GC_%': round(100 * cg / total, 2)}
    resumo = open(pasta + '/busco/short_summary.specific.hymenoptera_odb12.p_ctg.txt').read()
    m = re.search(r'C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%', resumo)
    r.update(zip(('BUSCO_C', 'BUSCO_S', 'BUSCO_D', 'BUSCO_F', 'BUSCO_M'), m.groups()))
    n_term = n_int = 0
    comprimentos = None
    for l in open(fcs + '/fcs_adaptor_report.txt'):
        if l[0] == '#':
            continue
        f = l.split('\t')
        for trecho in f[3].split(','):
            a, b = map(int, trecho.split('..'))
            if a <= 101 or int(f[1]) - b <= 100:
                n_term += 1
            else:
                n_int += 1
    r.update({'FCS_adaptador_pontas': n_term, 'FCS_adaptador_internos': n_int,
              'motivo_exato_nas_pontas': pontas, 'contigs_com_motivo_interno': interno})
    return r


antiga, nova, saida = sys.argv[1:4]
a, b = mede(antiga, saida + '/fcs/antiga'), mede(nova, saida + '/fcs/nova')
with open(saida + '/comparacao.tsv', 'w') as o:
    o.write('metrica\tantiga\tsem_adaptador\n')
    for k in a:
        o.write(f'{k}\t{a[k]}\t{b[k]}\n')
print(open(saida + '/comparacao.tsv').read())
