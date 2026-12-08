#!/usr/bin/env python3
"""Auxiliar de 53_triagem_contaminantes.sh.

janelas <softmask.fa> <dir>              janelas.fa (repetições como N)
resumo  <scaffolds.fa> <softmask.fa> <dir>   triagem_scaffolds.tsv, hits_nao_artropode.tsv, candidatos.fa,
                                         gc_cobertura.png (usa blastx_nr.tsv se existir)
Nada é removido da montagem.
"""
import collections
import gzip
import os
import re
import statistics
import sys

TAX = os.environ.get('TAXDUMP', '/data/databases/taxdump')
JANELA, MIN_LIVRE = 10_000, 1_000
MIN_NAO_ART = 1_000          # pb alinhados fora de Arthropoda para marcar o scaffold
MAX_MASC = 0.8               # critérios de perfil só em scaffolds com menos que isso mascarado
GRUPOS = [('Apidae', 'Apidae'), ('Arthropoda', 'outro artrópode'), ('Chordata', 'cordado'),
          ('Metazoa', 'outro animal'), ('Fungi', 'fungo'), ('Viridiplantae', 'planta'), ('Bacteria', 'bactéria'),
          ('Archaea', 'arqueia'), ('Viruses', 'vírus'), ('artificial sequences', 'sintético'),
          ('Eukaryota', 'outro eucarioto')]
ARTROPODE = {'Apidae', 'outro artrópode'}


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


def janelas(mask, d):
    n = livres = 0
    with open(d + '/janelas.fa.tmp', 'w') as o:
        for nome, seq in fasta(mask):
            seq = re.sub('[a-z]', 'N', seq)
            for i in range(0, len(seq), JANELA):
                w = seq[i:i + JANELA]
                k = len(w) - w.count('N')
                if k >= MIN_LIVRE:
                    o.write(f'>{nome}:{i + 1}-{i + len(w)}\n{w}\n')
                    n += 1
                    livres += k
    os.rename(d + '/janelas.fa.tmp', d + '/janelas.fa')
    print(f'{n} janelas; {livres} pb sem máscara')


def taxonomia(ids):
    novo = {}
    for l in open(TAX + '/merged.dmp'):
        a, b = l.replace('\t', '').split('|')[:2]
        if a in ids:
            novo[a] = b
    quero = {novo.get(i, i) for i in ids}
    info = {}
    for l in open(TAX + '/fullnamelineage.dmp'):
        tid, nome, lin = [x.strip() for x in l.split('|')[:3]]
        if tid in quero:
            termos = {t.strip() for t in lin.split(';')} | {nome}
            info[tid] = (nome, next((g for chave, g in GRUPOS if chave in termos), 'sem classificação'))
    return {i: info.get(novo.get(i, i), ('?', 'sem classificação')) for i in ids}


def segmentos(path):
    """Por janela, hits em ordem de bitscore, mantendo os que trazem >= 50% de trecho ainda não coberto."""
    hits = collections.defaultdict(list)
    for l in open(path):
        q, acc, tids, pid, _, a, b, ev, bit = l.rstrip('\n').split('\t')
        a, b = sorted((int(a), int(b)))
        hits[q].append((float(bit), a, b, tids.split(';')[0], acc, float(pid), ev))
    tax = taxonomia({h[3] for v in hits.values() for h in v})
    for q, v in hits.items():
        cob = []
        for bit, a, b, tid, acc, pid, ev in sorted(v, reverse=True):
            n = b - a + 1
            sobre = sum(max(0, min(b, y) - max(a, x) + 1) for x, y in cob)
            if n - sobre >= 0.5 * n:
                cob.append((a, b))
                yield q, a, b, max(0, n - sobre), tax[tid], acc, pid, ev


def resumo(asm, mask, d):
    sc = {}
    for nome, seq in fasta(asm):
        s = seq.upper()
        gc = s.count('G') + s.count('C')
        sc[nome] = {'pb': len(s), 'gc': 100 * gc / (len(s) - s.count('N')), 'aln': 0}
    for nome, seq in fasta(mask):
        sc[nome]['masc'] = sum(map(str.islower, seq)) / len(seq)
    with gzip.open(d + '/reads.paf.gz', 'rt') as fh:
        for l in fh:
            f = l.split('\t')
            if 'tp:A:P' in f:
                sc[f[5]]['aln'] += int(f[8]) - int(f[7])
    bancos = [('nt', d + '/blastn_core_nt.tsv')]
    if os.path.exists(d + '/blastx_nr.tsv'):
        bancos.append(('nr', d + '/blastx_nr.tsv'))
    grupos = {b: collections.defaultdict(collections.Counter) for b, _ in bancos}
    taxa = collections.defaultdict(collections.Counter)
    janelas_nao_art = set()
    with open(d + '/hits_nao_artropode.tsv', 'w') as o:
        o.write('banco\tjanela\tini_na_janela\tfim_na_janela\tpb_novos\tgrupo\ttaxon\tacesso\tidentidade\tevalue\n')
        for banco, path in bancos:
            for q, a, b, n, (taxon, grupo), acc, pid, ev in segmentos(path):
                nome = q.rsplit(':', 1)[0]
                grupos[banco][nome][grupo] += n          # blastx: coordenadas e pb também em nucleotídeos
                if grupo not in ARTROPODE:
                    o.write(f'{banco}\t{q}\t{a}\t{b}\t{n}\t{grupo}\t{taxon}\t{acc}\t{pid}\t{ev}\n')
                    taxa[nome][taxon] += n
                    janelas_nao_art.add(q)
    for nome, r in sc.items():
        r['cov'] = r['aln'] / r['pb']
    grandes = [r for r in sc.values() if r['pb'] >= 1_000_000]
    med_cov = statistics.median(r['cov'] for r in grandes)
    med_gc = statistics.median(r['gc'] for r in grandes)
    marcados = {}
    with open(d + '/triagem_scaffolds.tsv', 'w') as o:
        o.write('scaffold\tpb\tgc\tcobertura\tfracao_mascarada\t' +
                '\t'.join(f'{b}_grupo_principal\t{b}_pb_artropode\t{b}_pb_nao_artropode' for b, _ in bancos) +
                '\ttaxa_nao_artropode\tmarcas\n')
        for nome, r in sc.items():
            col, nao = [], 0
            for b, _ in bancos:
                g = grupos[b].get(nome, {})
                art = sum(v for k, v in g.items() if k in ARTROPODE)
                fora = sum(g.values()) - art
                nao = max(nao, fora)
                col += [max(g, key=g.get) if g else '-', str(art), str(fora)]
            marcas = []
            if nao >= MIN_NAO_ART:
                marcas.append('taxon')
            if r['masc'] < MAX_MASC:
                if not 0.25 * med_cov <= r['cov'] <= 4 * med_cov or abs(r['gc'] - med_gc) > 10:
                    marcas.append('perfil')
                if not any(grupos[b].get(nome) for b, _ in bancos):
                    marcas.append('sem_hit')
            marcados[nome] = marcas
            top = '; '.join(f'{t} ({n})' for t, n in taxa[nome].most_common(3))
            o.write(f"{nome}\t{r['pb']}\t{r['gc']:.2f}\t{r['cov']:.1f}\t{r['masc']:.3f}\t" +
                    '\t'.join(col) + f"\t{top or '-'}\t{','.join(marcas) or '-'}\n")
    ncand = 0
    with open(d + '/candidatos.fa', 'w') as o:
        for q, seq in fasta(d + '/janelas.fa'):
            m = marcados[q.rsplit(':', 1)[0]]
            if ('taxon' in m and q in janelas_nao_art) or 'perfil' in m or 'sem_hit' in m:
                o.write(f'>{q}\n{seq}\n')
                ncand += 1
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 7))
    pontos = collections.defaultdict(list)
    for nome, r in sc.items():
        g = grupos['nt'].get(nome)
        pontos[max(g, key=g.get) if g else 'sem hit'].append(r)
    for g, v in sorted(pontos.items(), key=lambda x: -len(x[1])):
        ax.scatter([r['gc'] for r in v], [max(r['cov'], 0.1) for r in v], s=[max(4, r['pb'] / 40_000) for r in v],
                   alpha=0.5, label=f'{g} ({len(v)})')
    ax.set_yscale('log')
    ax.set_xlabel('GC (%)')
    ax.set_ylabel('cobertura ONT (x)')
    ax.legend(title='grupo principal no core_nt')
    fig.savefig(d + '/gc_cobertura.png', dpi=150, bbox_inches='tight')
    cont = collections.Counter(m for v in marcados.values() for m in v)
    print(f'mediana (>= 1 Mb): cobertura {med_cov:.1f}x, GC {med_gc:.1f}% | marcas: {dict(cont)} | '
          f'janelas candidatas: {ncand}')


if __name__ == '__main__':
    {'janelas': janelas, 'resumo': resumo}[sys.argv[1]](*sys.argv[2:])
