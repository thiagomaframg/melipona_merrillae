#!/usr/bin/env python3
"""Resume atipicos_sem_mascara/blastn_core_nt.tsv: por scaffold, pb cobertos (união) por grupo taxonômico do melhor
hit de cada trecho, táxons principais e trechos fora de Arthropoda. Só leitura da montagem.
Uso: python -I -B 72_atipicos_resumo.py"""
import collections
import importlib.util
import os

P = os.path.expanduser('~/projetos/asf/seminigra')
os.environ['TAXDUMP'] = P + '/53_triagem_contaminantes/taxdump'
spec = importlib.util.spec_from_file_location('tr', P + '/scripts/53_triagem_resumo.py')
tr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tr)
O = P + '/70_triagem_contaminantes/atipicos_sem_mascara'


def janela(q):                       # scaffold_X_sliding:ini-fim -> (scaffold_X, ini)
    nome, faixa = q.rsplit(':', 1)
    return nome.replace('_sliding', ''), int(faixa.split('-')[0])


tam = {janela(q)[0]: 0 for q, _ in tr.fasta(O + '/janelas.fa')}
for q, s in tr.fasta(O + '/janelas.fa'):
    tam[janela(q)[0]] += len(s)
cob = collections.defaultdict(list)
grupo = collections.defaultdict(collections.Counter)
taxa = collections.defaultdict(collections.Counter)
fora = []
for q, a, b, n, (taxon, g), acc, pid, ev in tr.segmentos(O + '/blastn_core_nt.tsv'):
    nome, ini = janela(q)
    cob[nome].append((ini + a - 1, ini + b - 1))
    grupo[nome][g] += n
    taxa[nome][taxon] += n
    if g not in tr.ARTROPODE:
        fora.append((nome, ini + a - 1, ini + b - 1, n, g, taxon, acc, pid))


def uniao(iv):
    tot = fim = 0
    for a, b in sorted(iv):
        if b > fim:
            tot += b - max(a - 1, fim)
            fim = b
    return tot


with open(O + '/resumo.tsv', 'w') as o:
    o.write('scaffold\tpb\tpb_com_hit\tpct_com_hit\tpb_por_grupo\ttaxa_principais\n')
    for nome, n in tam.items():
        c = uniao(cob[nome])
        o.write(f"{nome}\t{n}\t{c}\t{100 * c / n:.1f}\t" +
                '; '.join(f'{k} {v}' for k, v in grupo[nome].most_common()) + '\t' +
                '; '.join(f'{k} ({v})' for k, v in taxa[nome].most_common(4)) + '\n')
with open(O + '/hits_nao_artropode.tsv', 'w') as o:
    o.write('scaffold\tini\tfim\tpb_novos\tgrupo\ttaxon\tacesso\tidentidade\n')
    for x in fora:
        o.write('\t'.join(map(str, x)) + '\n')
print(open(O + '/resumo.tsv').read())
print('trechos fora de Arthropoda:', len(fora))
for x in sorted(fora, key=lambda x: -x[3])[:25]:
    print('  ', *x)
