#!/usr/bin/env python3
"""Apoio das leituras perto do começo dos dois contigs com resto de adaptador (só leitura; não altera nada).
Rodar em 61_juncoes_purge/pontas (aln.paf = leituras realinhadas com -c --eqx contra os dois contigs).
"atravessa" = alinhamento da mesma leitura que passa pela posição com >= 200 pb de cada lado."""
import collections

SIT = {'ptg000397l': (1569, 1589), 'ptg001512l': (1002, 1029)}
aln = collections.defaultdict(list)
for l in open('aln.paf'):
    f = l.rstrip('\n').split('\t')
    aln[f[5]].append(dict(q=f[0], ql=int(f[1]), qs=int(f[2]), qe=int(f[3]), st=f[4], s=int(f[7]), e=int(f[8]),
                          idt=int(f[9]) / max(1, int(f[10])), mq=int(f[11])))
for c, (a, b) in SIT.items():
    v = aln[c]
    print(f'== {c}: sítio {a}-{b}; {len(v)} alinhamentos')
    print('posição\tatravessa(todas)\tatravessa(mapq>=20)\tcomeçam_aqui(+-50)')
    for p in [300, 600, a - 100, a, b, b + 50, b + 100, b + 200, b + 300, b + 500, b + 1000, b + 2000, b + 4000]:
        sp = [x for x in v if x['s'] <= p - 200 and x['e'] >= p + 200]
        ini = sum(abs(x['s'] - p) <= 50 for x in v)
        print(f'{p}\t{len(sp)}\t{sum(x["mq"] >= 20 for x in sp)}\t{ini}')
    print('alinhamentos que começam antes de sítio+1000 (ordenados pelo começo no contig):')
    print('leitura\ttam\tfita\tctg_ini\tctg_fim\tsobra_antes\tsobra_depois\tidentidade\tmapq')
    for x in sorted((x for x in v if x['s'] < b + 1000), key=lambda x: x['s']):
        # sobra = pontas da leitura sem alinhamento, na orientação do contig
        ant, dep = (x['qs'], x['ql'] - x['qe']) if x['st'] == '+' else (x['ql'] - x['qe'], x['qs'])
        print(f'{x["q"][:8]}\t{x["ql"]}\t{x["st"]}\t{x["s"]}\t{x["e"]}\t{ant}\t{dep}\t{x["idt"]:.3f}\t{x["mq"]}')
